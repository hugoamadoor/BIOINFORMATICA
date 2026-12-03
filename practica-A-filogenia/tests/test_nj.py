"""Pruebas del Neighbor-Joining propio (python -m pytest -q tests)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from neighbor_joining import ROOT, leer_y_validar_matriz, neighbor_joining, prueba_matriz_pequena  # noqa: E402
from verificacion import biparticiones, comparar_con_biopython, distancias_en_arbol, leer_arbol  # noqa: E402


def test_matriz_4x4():
    prueba_matriz_pequena()


def test_ejemplo_5_taxones_es_aditivo():
    et = list("abcde")
    m = np.array([[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]], float)
    arbol = leer_arbol(neighbor_joining(et, m))
    assert np.allclose(distancias_en_arbol(arbol, et), m)


@pytest.mark.parametrize("filas, mensaje", [
    ([[0, 1], [2, 0]], "simétrica"),
    ([[1, 1], [1, 0]], "diagonal"),
    ([[0, -1], [-1, 0]], "negativas"),
])
def test_validacion_rechaza(tmp_path, filas, mensaje):
    ruta = tmp_path / "m.csv"
    ruta.write_text("especie,A,B\n" + "\n".join(f"{e},{a},{b}" for e, (a, b) in zip("AB", filas)))
    with pytest.raises(ValueError, match=mensaje):
        leer_y_validar_matriz(ruta)


def test_cox1_igual_que_biopython():
    et, m = leer_y_validar_matriz(ROOT / "distancias.csv")
    topologia, dif = comparar_con_biopython(et, m)
    assert topologia and dif < 1e-5


def test_cox1_humano_y_chimpance_juntos():
    et, m = leer_y_validar_matriz(ROOT / "distancias.csv")
    assert frozenset({"Homo_sapiens", "Pan_troglodytes"}) in biparticiones(leer_arbol(neighbor_joining(et, m)))
