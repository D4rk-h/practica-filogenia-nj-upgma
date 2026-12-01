"""Neighbor-Joining (Saitou y Nei, 1987; formulación de Studier y Keppler, 1988).

Implementación PROPIA. Sólo usa NumPy para operar con matrices. No llama a
ninguna función de biblioteca que implemente NJ.

Para n nodos activos y matriz D:
    r_i     = Σ_k D_ik
    Q_ij    = (n − 2)·D_ij − r_i − r_j              (i ≠ j)
    (f, g)  = argmin Q_ij                             par que se une en el nodo u
    L_fu    = D_fg / 2 + (r_f − r_g) / (2(n − 2))
    L_gu    = D_fg − L_fu
    D_uk    = (D_fk + D_gk − D_fg) / 2                para cada k ≠ f, g
Cuando quedan 3 nodos (a, b, c) se unen a un nodo central con
    L_a = (D_ab + D_ac − D_bc) / 2, etc. (unión final).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .matrix import validate_matrix
from .tree import Tree


@dataclass
class NJStep:
    iteration: int
    labels: list[str]               # nodos activos al inicio de la iteración
    D: np.ndarray                   # matriz de distancias activa
    r: np.ndarray | None            # sumas por fila
    Q: np.ndarray | None            # matriz Q (diagonal = nan)
    pair: tuple[str, str]           # par unido
    q_min: float | None
    ties: list[tuple[str, str]]     # otros pares con el mismo Q mínimo
    new_node: str
    branches: dict[str, float]      # longitud de cada rama nueva
    new_distances: dict[str, float] = field(default_factory=dict)  # D(u, k)


def neighbor_joining(D, names, tol: float = 1e-9, tie_tol: float = 1e-12,
                     root_name: str = "centro") -> tuple[Tree, list[NJStep], list[tuple[str, str, float]]]:
    """Reconstruye un árbol NO enraizado por Neighbor-Joining.

    Devuelve ``(tree, log, edges)``: el árbol (raíz = trifurcación central
    sólo para poder escribir el Newick), el registro de iteraciones y la lista
    de aristas ``(padre, hijo, longitud)``.

    Desempate: si varios pares comparten el Q mínimo (|ΔQ| ≤ tie_tol) se toma
    el primero en orden fila-columna de la matriz activa y se registran los demás.
    """
    D = validate_matrix(D, tol).copy()
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0.0)
    labels = [str(x) for x in names]
    if len(labels) != D.shape[0]:
        raise ValueError("el número de nombres no coincide con la matriz")
    if len(set(labels)) != len(labels):
        raise ValueError("nombres de taxones repetidos")

    edges: list[tuple[str, str, float]] = []
    log: list[NJStep] = []
    n = len(labels)
    it = 0

    if n == 2:  # árbol trivial: una sola arista
        a, b = labels
        half = D[0, 1] / 2
        edges = [(root_name, a, half), (root_name, b, D[0, 1] - half)]
        log.append(NJStep(1, labels[:], D.copy(), None, None, (a, b), None, [], root_name,
                          {a: half, b: D[0, 1] - half}))
        return Tree.from_edges(edges, root_name), log, edges

    while n > 3:
        it += 1
        r = D.sum(axis=1)
        Q = (n - 2) * D - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        flat = int(np.argmin(Q))
        i, j = divmod(flat, n)
        i, j = min(i, j), max(i, j)
        qmin = Q[i, j]
        ties = [(labels[a], labels[b]) for a in range(n) for b in range(a + 1, n)
                if (a, b) != (i, j) and abs(Q[a, b] - qmin) <= tie_tol * max(1.0, abs(qmin))]

        dij = D[i, j]
        li = dij / 2 + (r[i] - r[j]) / (2 * (n - 2))
        lj = dij - li
        u = f"u{it}"
        keep = [k for k in range(n) if k not in (i, j)]
        dnew = 0.5 * (D[i, keep] + D[j, keep] - dij)

        Qlog = Q.copy()
        np.fill_diagonal(Qlog, np.nan)
        log.append(NJStep(it, labels[:], D.copy(), r.copy(), Qlog, (labels[i], labels[j]), float(qmin),
                          ties, u, {labels[i]: float(li), labels[j]: float(lj)},
                          {labels[k]: float(v) for k, v in zip(keep, dnew)}))
        edges += [(u, labels[i], float(li)), (u, labels[j], float(lj))]

        # nueva matriz: el nodo u ocupa la posición 0
        Dn = np.zeros((n - 1, n - 1))
        Dn[1:, 1:] = D[np.ix_(keep, keep)]
        Dn[0, 1:] = Dn[1:, 0] = dnew
        D, labels, n = Dn, [u] + [labels[k] for k in keep], n - 1

    # unión final de los tres nodos restantes
    it += 1
    a, b, c = labels
    la = (D[0, 1] + D[0, 2] - D[1, 2]) / 2
    lb = (D[0, 1] + D[1, 2] - D[0, 2]) / 2
    lc = (D[0, 2] + D[1, 2] - D[0, 1]) / 2
    log.append(NJStep(it, labels[:], D.copy(), None, None, (a, b), None, [], root_name,
                      {a: float(la), b: float(lb), c: float(lc)}))
    edges += [(root_name, a, float(la)), (root_name, b, float(lb)), (root_name, c, float(lc))]
    return Tree.from_edges(edges, root_name, rooted=False), log, edges


def _fmt_matrix(M: np.ndarray, labels: list[str], width: int = 10, prec: int = 5) -> str:
    short = [s[:width] for s in labels]
    head = " " * (width + 1) + " ".join(f"{s:>{width}}" for s in short)
    rows = [head]
    for s, row in zip(short, M):
        cells = " ".join(f"{'—':>{width}}" if np.isnan(v) else f"{v:>{width}.{prec}f}" for v in row)
        rows.append(f"{s:<{width}} {cells}")
    return "\n".join(rows)


def format_log(log: list[NJStep], prec: int = 5) -> str:
    """Registro legible de las iteraciones (nodos, r, Q, par, ramas, distancias nuevas)."""
    out = []
    for s in log:
        if s.Q is None:
            out.append(f"=== Unión final (iteración {s.iteration}) · nodos {s.labels} ===")
            out.append(_fmt_matrix(s.D, s.labels, prec=prec))
            for k, v in s.branches.items():
                out.append(f"  rama {s.new_node} — {k}: {v:.{prec}f}")
            continue
        out.append(f"=== Iteración {s.iteration} · {len(s.labels)} nodos activos ===")
        out.append("D:\n" + _fmt_matrix(s.D, s.labels, prec=prec))
        out.append("r: " + ", ".join(f"{l}={v:.{prec}f}" for l, v in zip(s.labels, s.r)))
        out.append("Q:\n" + _fmt_matrix(s.Q, s.labels, prec=prec))
        out.append(f"Q mínimo = {s.q_min:.{prec}f} → se unen {s.pair[0]} + {s.pair[1]} en {s.new_node}")
        if s.ties:
            out.append(f"  (empate con: {s.ties}; se toma el primero en orden fila-columna)")
        for k, v in s.branches.items():
            out.append(f"  rama {s.new_node} — {k}: {v:.{prec}f}")
        out.append("  D(" + s.new_node + ", k): " +
                   ", ".join(f"{k}={v:.{prec}f}" for k, v in s.new_distances.items()))
    return "\n".join(out)


def log_to_rows(log: list[NJStep]) -> list[dict]:
    """Registro en forma tabular (para CSV)."""
    rows = []
    for s in log:
        rows.append({
            "iteracion": s.iteration,
            "nodos_activos": ";".join(s.labels),
            "par_unido": " + ".join(s.pair) if s.Q is not None else "unión final",
            "Q_min": s.q_min,
            "empates": "; ".join(" + ".join(t) for t in s.ties),
            "nuevo_nodo": s.new_node,
            "ramas": "; ".join(f"{k}={v:.9f}" for k, v in s.branches.items()),
            "distancias_nuevas": "; ".join(f"{k}={v:.9f}" for k, v in s.new_distances.items()),
        })
    return rows
