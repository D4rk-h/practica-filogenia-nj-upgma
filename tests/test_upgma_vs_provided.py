"""La reimplementación propia de UPGMA reproduce el árbol del script proporcionado."""
from pathlib import Path

import numpy as np
import pytest

from filogenia import parse_newick, read_matrix, robinson_foulds, upgma

DATA = Path(__file__).resolve().parents[1] / "data"


def test_upgma_matches_provided_newick():
    D, names = read_matrix(DATA / "distancias.csv")
    own, steps = upgma(D, names)
    provided = parse_newick((DATA / "arbol-upgma.nwk").read_text())
    assert own.clusters() == provided.clusters()          # mismos clados enraizados
    assert robinson_foulds(own, provided) == 0
    assert np.allclose(own.patristic_matrix(names), provided.patristic_matrix(names), atol=1e-8)
    assert [s["distance"] for s in steps] == pytest.approx([0.08690, 0.10473, 0.14635, 0.15045], abs=1e-5)


def test_upgma_is_ultrametric():
    D, names = read_matrix(DATA / "distancias.csv")
    tree, _ = upgma(D, names)
    depths = []

    def rec(n, d):
        if n.is_leaf():
            depths.append(d)
        for c in n.children:
            rec(c, d + c.length)

    rec(tree.root, 0.0)
    assert max(depths) - min(depths) < 1e-12
