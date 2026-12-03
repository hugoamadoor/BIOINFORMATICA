"""Pruebas sin Internet ni BLAST (python -m pytest -q tests)."""
import os
import sys
from types import SimpleNamespace as H

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from Bio.Seq import Seq  # noqa: E402

from comun import especie  # noqa: E402
from ej1_meningitis import SECUENCIA_LCR  # noqa: E402
from ej2_enzimas import ADN_GEISER, seis_marcos  # noqa: E402
from ej3_genoma_humano import exones_del_gen  # noqa: E402
from ej4_arbol_vida import mejor_por_especie  # noqa: E402


def test_secuencia_del_paciente_sin_espacios():
    assert SECUENCIA_LCR == SECUENCIA_LCR.strip() and set(SECUENCIA_LCR) <= set("ACGT")


def test_seis_marcos():
    marcos = seis_marcos(Seq(ADN_GEISER))
    assert list(marcos) == ["+1", "+2", "+3", "-1", "-2", "-3"]
    assert marcos["+1"].startswith("LSWDLAKV")


def test_especie_entre_corchetes():
    assert especie("hemoglobin subunit alpha [Homo sapiens]") == "Homo sapiens"
    assert especie("RecName: Full=Insulin") == ""


def hsp(q0, q1, h0, ident, bits, marco=1):
    return H(query_start=q0, query_end=q1, query_span=q1 - q0, hit_start=h0, hit_end=h0 + 3 * (q1 - q0), hit_frame=marco,
             ident_num=ident, aln_span=100, bitscore=bits)


def test_exones_descarta_parientes_y_ordena():
    exon1, exon2 = hsp(0, 30, 5000, 100, 60), hsp(30, 100, 4000, 99, 150)
    pariente = hsp(25, 100, 9000, 93, 120)       # gen parecido al lado: misma parte de la proteína
    lejano = hsp(0, 30, 900_000, 100, 50)        # fuera de la ventana
    otra_hebra = hsp(100, 140, 3000, 100, 40, marco=-2)
    hit = H(hsps=[exon1, exon2, pariente, lejano, otra_hebra])
    assert exones_del_gen(hit) == [exon1, exon2]


def test_mejor_por_especie():
    hits = [H(description="hemoglobin alpha [Homo sapiens]"), H(description="hb alpha [Homo sapiens]"),
            H(description="hemoglobin alpha [Mus musculus]")]
    assert [n for n, _ in mejor_por_especie(hits)] == ["Homo sapiens", "Mus musculus"]


def test_en_orden_quita_un_hsp_fuera_de_sitio():
    from ej3_genoma_humano import en_orden
    a, b, c = hsp(0, 30, 9000, 100, 60, -1), hsp(30, 60, 8000, 100, 60, -1), hsp(60, 90, 7000, 100, 60, -1)
    intruso = hsp(40, 55, 12000, 90, 30, -1)  # repetición en otra parte del gen, fuera de orden
    assert en_orden([a, b, intruso, c]) == [a, b, c]
