"""Lectura y validación de matrices de distancias (código propio)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

TOL = 1e-9


class MatrixError(ValueError):
    """La matriz no es una matriz de distancias válida."""


def validate_matrix(D, tol: float = TOL) -> np.ndarray:
    """Comprueba que D es cuadrada, finita, simétrica, con diagonal nula y no negativa.

    Las comparaciones usan una tolerancia absoluta ``tol`` para absorber el
    redondeo de los valores escritos en CSV. Devuelve la matriz como float.
    """
    D = np.asarray(D, dtype=float)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise MatrixError(f"la matriz no es cuadrada: forma {D.shape}")
    if D.shape[0] < 2:
        raise MatrixError("se necesitan al menos 2 taxones")
    if not np.all(np.isfinite(D)):
        raise MatrixError("la matriz contiene NaN o infinitos")
    asym = np.max(np.abs(D - D.T))
    if asym > tol:
        raise MatrixError(f"la matriz no es simétrica (máx |D-Dᵀ| = {asym:.3g})")
    diag = np.max(np.abs(np.diag(D)))
    if diag > tol:
        raise MatrixError(f"la diagonal no es nula (máx |d_ii| = {diag:.3g})")
    if D.min() < -tol:
        raise MatrixError(f"hay distancias negativas (mín = {D.min():.3g})")
    return D


def read_matrix(path: str | Path, tol: float = TOL) -> tuple[np.ndarray, list[str]]:
    """Lee un CSV como el ``distancias.csv`` de ``procesar_datos.py``.

    Formato: primera fila ``especie,<n1>,...,<nk>`` y una fila por taxón.
    Comprueba además que los nombres de filas y columnas coinciden y en el mismo orden.
    """
    df = pd.read_csv(path, index_col=0)
    rows = [str(x).strip() for x in df.index]
    cols = [str(x).strip() for x in df.columns]
    if rows != cols:
        raise MatrixError(f"filas y columnas no coinciden: {rows} vs {cols}")
    D = validate_matrix(df.to_numpy(dtype=float), tol)
    # Simetrizamos para eliminar diferencias por debajo de la tolerancia.
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0.0)
    return D, rows
