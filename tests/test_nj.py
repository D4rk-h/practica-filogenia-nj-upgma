from pathlib import Path

import numpy as np
import pytest

from filogenia import neighbor_joining, parse_newick, read_matrix, robinson_foulds, validate_matrix
from filogenia.matrix import MatrixError

DATA = Path(__file__).resolve().parents[1] / "data"

# Matriz aditiva de ejemplo (Studier y Keppler 1988 / Wikipedia "Neighbor joining").
SK = np.array([[0, 5, 9, 9, 8],
               [5, 0, 10, 10, 9],
               [9, 10, 0, 8, 7],
               [9, 10, 8, 0, 3],
               [8, 9, 7, 3, 0]], float)
SK_NAMES = list("abcde")


# ---------- validación de la matriz ----------
@pytest.mark.parametrize("bad, msg", [
    (np.zeros((2, 3)), "cuadrada"),
    (np.array([[0, 1], [2, 0]]), "simétrica"),
    (np.array([[1, 1], [1, 0]]), "diagonal"),
    (np.array([[0, -1], [-1, 0]]), "negativas"),
    (np.array([[0, np.nan], [np.nan, 0]]), "NaN"),
    (np.zeros((1, 1)), "al menos 2"),
])
def test_validate_rejects(bad, msg):
    with pytest.raises(MatrixError, match=msg):
        validate_matrix(bad)


def test_validate_tolerance():
    D = SK.copy()
    D[0, 1] += 1e-12           # asimetría por redondeo: se acepta
    D[2, 2] = -1e-12
    validate_matrix(D)
    D[0, 1] += 1e-3            # asimetría real: se rechaza
    with pytest.raises(MatrixError):
        validate_matrix(D)


# ---------- matriz de resultado conocido ----------
def test_known_matrix_branch_lengths():
    tree, log, edges = neighbor_joining(SK, SK_NAMES)
    # Primera iteración: Q(a,b) = 3·5 − 31 − 34 = −50 (mínimo)
    assert log[0].pair == ("a", "b")
    assert log[0].q_min == pytest.approx(-50)
    assert log[0].branches == pytest.approx({"a": 2.0, "b": 3.0})
    # Ramas esperadas: a 2, b 3, u–v 3, c 4, v–w 2, d 2, e 1
    lens = tree.edge_lengths_by_split()
    expected = {frozenset("a"): 2, frozenset("b"): 3, frozenset("c"): 4, frozenset("d"): 2,
                frozenset("e"): 1, frozenset("ab"): 3, frozenset("de"): 2}
    assert set(lens) == set(expected)
    for k, v in expected.items():
        assert lens[k] == pytest.approx(v)
    # Una matriz aditiva se reproduce exactamente
    assert np.allclose(tree.patristic_matrix(SK_NAMES), SK)


def test_two_and_three_taxa():
    t2, _, _ = neighbor_joining([[0, 4], [4, 0]], ["x", "y"])
    assert t2.patristic_matrix(["x", "y"])[0, 1] == pytest.approx(4)
    D3 = np.array([[0, 3, 4], [3, 0, 5], [4, 5, 0]], float)
    t3, log, _ = neighbor_joining(D3, list("xyz"))
    assert log[-1].branches == pytest.approx({"x": 1, "y": 2, "z": 3})
    assert np.allclose(t3.patristic_matrix(list("xyz")), D3)


def test_names_mismatch():
    with pytest.raises(ValueError):
        neighbor_joining(SK, list("abc"))


# ---------- Newick, splits y RF ----------
def test_newick_roundtrip_and_rf_invariance():
    tree, _, _ = neighbor_joining(SK, SK_NAMES)
    back = parse_newick(tree.to_newick())
    assert robinson_foulds(tree, back) == 0
    assert np.allclose(back.patristic_matrix(SK_NAMES), SK)
    # Mismo árbol no enraizado escrito con otra raíz y otro orden
    other = parse_newick("((d:2,e:1):2,c:4,(b:3,a:2):3);")
    rooted = parse_newick("(((a:2,b:3):3,c:4):1,(e:1,d:2):1);")
    assert robinson_foulds(tree, other) == 0
    assert robinson_foulds(tree, rooted) == 0
    assert np.allclose(rooted.patristic_matrix(SK_NAMES), SK)
    different = parse_newick("((a:1,c:1):1,b:1,(d:1,e:1):1);")
    assert robinson_foulds(tree, different) == 2


def test_parse_quoted_and_internal_labels():
    t = parse_newick("(('Homo sapiens':0.1,Pan_troglodytes:0.2)95:0.05,Gorilla_gorilla:0.3);")
    assert sorted(t.leaves()) == ["Gorilla gorilla", "Homo sapiens", "Pan troglodytes"]


# ---------- COX1 ----------
def test_cox1_nj_matches_reference_values():
    D, names = read_matrix(DATA / "distancias.csv")
    tree, log, _ = neighbor_joining(D, names)
    assert log[0].pair == ("Pongo pygmaeus", "Hylobates lar")
    assert log[0].q_min == pytest.approx(-0.7348, abs=1e-4)
    assert log[0].branches["Pongo pygmaeus"] == pytest.approx(0.07490, abs=1e-5)
    assert log[0].branches["Hylobates lar"] == pytest.approx(0.07815, abs=1e-5)
    assert log[1].ties, "en la iteración 2 hay un empate exacto de Q"
    splits = tree.splits()
    assert frozenset({"Homo sapiens", "Pan troglodytes"}) in splits
    assert frozenset({"Pongo pygmaeus", "Hylobates lar"}) in splits
    # Comparación con el UPGMA oficial: misma topología no enraizada
    upgma = parse_newick((DATA / "arbol-upgma.nwk").read_text())
    assert robinson_foulds(tree, upgma) == 0


def test_own_code_does_not_use_library_nj():
    src = Path(__file__).resolve().parents[1] / "src" / "filogenia"
    for f in src.glob("*.py"):
        text = f.read_text(encoding="utf-8")
        assert "from Bio" not in text and "import Bio" not in text, f"{f.name} importa Biopython"
        assert "DistanceTreeConstructor" not in text
