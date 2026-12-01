"""UPGMA — reimplementación PROPIA usada sólo para comprobar y comparar.

El UPGMA oficial de la práctica es el bucle de ``provided/procesar_datos.py``;
este módulo reproduce la misma regla (media ponderada por tamaño de grupo y
altura = d/2) para poder trabajar con la misma matriz en los notebooks/tests.
"""
from __future__ import annotations

import numpy as np

from .matrix import validate_matrix
from .tree import Node, Tree


def upgma(D, names) -> tuple[Tree, list[dict]]:
    D = validate_matrix(D)
    clusters = {n: {"size": 1, "height": 0.0, "node": Node(n)} for n in names}
    dist = {frozenset([names[i], names[j]]): float(D[i, j])
            for i in range(len(names)) for j in range(i)}
    steps = []
    c = 0
    while len(clusters) > 1:
        key = min(dist, key=lambda k: (dist[k], tuple(sorted(k))))
        x, y = sorted(key)
        d = dist[key]
        h = d / 2
        cx, cy = clusters.pop(x), clusters.pop(y)
        c += 1
        new = f"G{c}"
        cx["node"].length = h - cx["height"]
        cy["node"].length = h - cy["height"]
        nd = {z: (cx["size"] * dist[frozenset([x, z])] + cy["size"] * dist[frozenset([y, z])])
                 / (cx["size"] + cy["size"]) for z in clusters}
        steps.append({"step": c, "a": x, "b": y, "distance": d, "height": h, "new": new, "updated": nd})
        dist = {k: v for k, v in dist.items() if x not in k and y not in k}
        clusters[new] = {"size": cx["size"] + cy["size"], "height": h,
                         "node": Node(None, None, [cx["node"], cy["node"]])}
        for z, v in nd.items():
            dist[frozenset([new, z])] = v
    root = next(iter(clusters.values()))["node"]
    return Tree(root, rooted=True), steps
