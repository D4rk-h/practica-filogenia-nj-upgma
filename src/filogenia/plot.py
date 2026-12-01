"""Representación gráfica de árboles (código propio sobre matplotlib).

- ``plot_unrooted``: algoritmo de ángulos iguales (equal-angle, Felsenstein)
  para árboles no enraizados como el de NJ.
- ``plot_rooted``: filograma rectangular para árboles enraizados (UPGMA).
"""
from __future__ import annotations

import math

import matplotlib.pyplot as plt

from .tree import Node, Tree


def _nleaves(n: Node) -> int:
    return 1 if n.is_leaf() else sum(_nleaves(c) for c in n.children)


def plot_unrooted(tree: Tree, ax=None, title: str | None = None, label_map=None,
                  show_lengths: bool = True, prec: int = 4):
    label_map = label_map or {}
    ax = ax or plt.gca()
    total = _nleaves(tree.root)
    pts = []

    def rec(n: Node, x: float, y: float, a0: float, a1: float):
        start = a0
        for c in n.children:
            w = (a1 - a0) * _nleaves(c) / (total if n is tree.root else _nleaves(n))
            mid = start + w / 2
            L = c.length or 0.0
            x2, y2 = x + L * math.cos(mid), y + L * math.sin(mid)
            ax.plot([x, x2], [y, y2], color="#1f4e79", lw=2)
            if show_lengths:
                ax.text((x + x2) / 2, (y + y2) / 2, f"{L:.{prec}f}", fontsize=8, color="#7a3e00",
                        ha="center", va="center", bbox=dict(fc="white", ec="none", alpha=.75, pad=.5))
            if c.is_leaf():
                pts.append((x2, y2))
                ha = "left" if math.cos(mid) >= 0 else "right"
                off = 0.004
                ax.text(x2 + off * math.cos(mid), y2 + off * math.sin(mid),
                        label_map.get(c.name, c.name), ha=ha, va="center", fontsize=11, style="italic")
            else:
                ax.plot([x2], [y2], "o", color="#1f4e79", ms=4)
            rec(c, x2, y2, start, start + w)
            start += w

    rec(tree.root, 0.0, 0.0, 0.0, 2 * math.pi)
    ax.plot([0], [0], "s", color="#c0392b", ms=6)
    xs = [p[0] for p in pts] + [0]
    ys = [p[1] for p in pts] + [0]
    pad = 0.35 * max(max(xs) - min(xs), max(ys) - min(ys))
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(min(ys) - pad * .5, max(ys) + pad * .5)
    ax.set_aspect("equal")
    ax.axis("off")
    if title:
        ax.set_title(title)
    return ax


def plot_rooted(tree: Tree, ax=None, title: str | None = None, label_map=None,
                show_lengths: bool = True, prec: int = 4, xlabel: str = "distancia p"):
    label_map = label_map or {}
    ax = ax or plt.gca()
    leaf_y = {}
    counter = [0]

    def ycoord(n: Node) -> float:
        if n.is_leaf():
            leaf_y[id(n)] = counter[0]
            counter[0] += 1
            return leaf_y[id(n)]
        ys = [ycoord(c) for c in n.children]
        leaf_y[id(n)] = sum(ys) / len(ys)
        return leaf_y[id(n)]

    ycoord(tree.root)
    maxx = [0.0]

    def draw(n: Node, x: float):
        y = leaf_y[id(n)]
        if n.children:
            ys = [leaf_y[id(c)] for c in n.children]
            ax.plot([x, x], [min(ys), max(ys)], color="#1f4e79", lw=2)
        for c in n.children:
            L = c.length or 0.0
            yc = leaf_y[id(c)]
            ax.plot([x, x + L], [yc, yc], color="#1f4e79", lw=2)
            if show_lengths:
                ax.text(x + L / 2, yc + 0.12, f"{L:.{prec}f}", fontsize=8, color="#7a3e00", ha="center")
            if c.is_leaf():
                ax.text(x + L + 0.002, yc, label_map.get(c.name, c.name), va="center", fontsize=11,
                        style="italic")
                maxx[0] = max(maxx[0], x + L)
            draw(c, x + L)

    draw(tree.root, 0.0)
    ax.set_xlim(-0.003, maxx[0] * 1.45)
    ax.set_ylim(counter[0] - 0.4, -0.6)
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel(xlabel)
    if title:
        ax.set_title(title)
    return ax
