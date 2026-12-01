"""Estructura de árbol, Newick, biparticiones (splits), Robinson-Foulds y
distancias patrísticas. Código propio (sin dependencias de bibliotecas de filogenia).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from itertools import combinations

import numpy as np


@dataclass
class Node:
    name: str | None = None
    length: float | None = None          # longitud de la rama hacia el padre
    children: list["Node"] = field(default_factory=list)

    def is_leaf(self) -> bool:
        return not self.children


class Tree:
    """Árbol con raíz explícita. Un árbol no enraizado se representa con una
    raíz de grado 3 (trifurcación basal), como hace el Newick de NJ."""

    def __init__(self, root: Node, rooted: bool):
        self.root = root
        self.rooted = rooted

    # ---------- construcción ----------
    @classmethod
    def from_edges(cls, edges: list[tuple[str, str, float]], root: str, rooted: bool = False) -> "Tree":
        """Construye el árbol a partir de aristas (u, v, longitud) no dirigidas."""
        adj: dict[str, list[tuple[str, float]]] = {}
        for u, v, w in edges:
            adj.setdefault(u, []).append((v, w))
            adj.setdefault(v, []).append((u, w))
        internal = {u for u, *_ in edges} | {"centro"}

        def build(name: str, parent: str | None, length: float | None) -> Node:
            kids = [build(n, name, w) for n, w in adj.get(name, []) if n != parent]
            label = None if (kids and name in internal) else name
            return Node(label, length, kids)

        return cls(build(root, None, None), rooted)

    # ---------- recorridos ----------
    def nodes(self):
        stack = [self.root]
        while stack:
            n = stack.pop()
            yield n
            stack.extend(reversed(n.children))

    def leaves(self) -> list[str]:
        return [n.name for n in self.nodes() if n.is_leaf()]

    # ---------- Newick ----------
    def to_newick(self, precision: int = 9, underscores: bool = False) -> str:
        def fmt_name(s):
            if s is None:
                return ""
            return s.replace(" ", "_") if underscores else s

        def rec(n: Node) -> str:
            s = fmt_name(n.name) if n.is_leaf() else "(" + ",".join(rec(c) for c in n.children) + ")"
            if n.length is not None:
                s += f":{n.length:.{precision}f}"
            return s

        return rec(self.root) + ";"

    # ---------- splits ----------
    def leaf_sets(self) -> list[frozenset]:
        """Conjunto de hojas bajo cada nodo (excepto la raíz)."""
        out = []

        def rec(n: Node) -> frozenset:
            s = frozenset([n.name]) if n.is_leaf() else frozenset().union(*(rec(c) for c in n.children))
            if n is not self.root:
                out.append(s)
            return s

        rec(self.root)
        return out

    def splits(self) -> set[frozenset]:
        """Biparticiones no triviales del árbol NO enraizado (ignora la raíz).

        Cada split se normaliza con ``_canon`` (lado menor; si empatan, el que no
        contiene la primera hoja en orden alfabético), de modo que dos Newick distintos del mismo árbol
        no enraizado producen exactamente el mismo conjunto."""
        taxa = frozenset(self.leaves())
        res = set()
        for s in self.leaf_sets():
            side = _canon(s, taxa)
            if 2 <= len(side) <= len(taxa) - 2:
                res.add(side)
        return res

    def clusters(self) -> set[frozenset]:
        """Clados (grupos monofiléticos) del árbol ENRAIZADO, de tamaño ≥ 2."""
        return {s for s in self.leaf_sets() if len(s) >= 2}

    # ---------- distancias ----------
    def patristic_matrix(self, names: list[str]) -> np.ndarray:
        """Distancia por el árbol (suma de ramas) entre cada par de hojas."""
        # distancia de cada nodo a la raíz y lista de ancestros
        depth: dict[int, float] = {}
        anc: dict[int, list[int]] = {}
        byname: dict[str, Node] = {}

        def rec(n: Node, d: float, path: list[int]):
            depth[id(n)] = d
            anc[id(n)] = path + [id(n)]
            if n.is_leaf():
                byname[n.name] = n
            for c in n.children:
                rec(c, d + (c.length or 0.0), anc[id(n)])

        rec(self.root, 0.0, [])
        k = len(names)
        P = np.zeros((k, k))
        for i, j in combinations(range(k), 2):
            a, b = byname[names[i]], byname[names[j]]
            pa, pb = anc[id(a)], anc[id(b)]
            lca = [x for x, y in zip(pa, pb) if x == y][-1]
            P[i, j] = P[j, i] = depth[id(a)] + depth[id(b)] - 2 * depth[lca]
        return P

    def edge_lengths_by_split(self) -> dict[frozenset, float]:
        """Longitud de cada rama del árbol no enraizado, indexada por la
        bipartición que define (incluye ramas terminales). Las dos ramas que
        cuelgan de una raíz binaria se suman, porque en el árbol no enraizado
        forman una sola arista."""
        taxa = frozenset(self.leaves())
        out: dict[frozenset, float] = {}

        def rec(n: Node) -> frozenset:
            s = frozenset([n.name]) if n.is_leaf() else frozenset().union(*(rec(c) for c in n.children))
            if n is not self.root:
                key = _canon(s, taxa)
                out[key] = out.get(key, 0.0) + (n.length or 0.0)
            return s

        rec(self.root)
        return out


def _canon(side: frozenset, taxa: frozenset) -> frozenset:
    """Representante canónico de la bipartición {side | taxa − side}."""
    other = taxa - side
    if len(side) != len(other):
        return frozenset(side if len(side) < len(other) else other)
    return frozenset(other if min(taxa) in side else side)


def robinson_foulds(t1: Tree, t2: Tree) -> int:
    """Distancia Robinson-Foulds (no enraizada) = |S1 Δ S2|."""
    if set(t1.leaves()) != set(t2.leaves()):
        raise ValueError("los árboles no tienen las mismas hojas")
    return len(t1.splits() ^ t2.splits())


# ---------------- parser Newick ----------------
_TOKEN = re.compile(r"\s*('(?:[^']|'')*'|[(),:;]|[^(),:;]+)")


def parse_newick(text: str, underscores_to_spaces: bool = True, rooted: bool | None = None) -> Tree:
    """Parser Newick propio (nombres, longitudes, comillas simples, soportes ignorados)."""
    tokens = [t.strip() for t in _TOKEN.findall(text.strip()) if t.strip()]
    pos = 0

    def peek():
        return tokens[pos] if pos < len(tokens) else None

    def take():
        nonlocal pos
        pos += 1
        return tokens[pos - 1]

    def label(raw: str | None) -> str | None:
        if raw is None:
            return None
        if raw.startswith("'"):
            return raw[1:-1].replace("''", "'")
        return raw.replace("_", " ") if underscores_to_spaces else raw

    def node() -> Node:
        n = Node()
        if peek() == "(":
            take()
            n.children.append(node())
            while peek() == ",":
                take()
                n.children.append(node())
            if take() != ")":
                raise ValueError("Newick mal formado: falta ')'")
            if peek() not in (None, ",", ")", ":", ";"):
                take()  # etiqueta interna / soporte: se ignora
        elif peek() not in (",", ")", ":", ";"):
            n.name = label(take())
        if peek() == ":":
            take()
            n.length = float(take())
        return n

    root = node()
    if peek() == ";":
        take()
    if rooted is None:
        rooted = len(root.children) == 2
    return Tree(root, rooted)
