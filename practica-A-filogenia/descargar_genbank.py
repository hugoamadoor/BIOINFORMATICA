"""Descarga los cinco registros GenBank que necesita procesar_datos.py (código del grupo).

Uso:
    export NCBI_EMAIL=tu_correo@ulpgc.es
    python descargar_genbank.py

Guarda genbank/sequence_<acceso>.gb, con los nombres que espera procesar_datos.py.
Son los genomas mitocondriales completos de RefSeq; COX1 se extrae después de ellos.
"""
import os
from pathlib import Path

from Bio import Entrez

Entrez.email = os.environ.get("NCBI_EMAIL", "alumno.0000@ulpgc.es")
ROOT = Path(__file__).resolve().parent
ACCESOS = {
    "NC_012920.1": "Homo sapiens",
    "NC_001643.1": "Pan troglodytes",
    "NC_001645.1": "Gorilla gorilla",
    "NC_001646.1": "Pongo pygmaeus",
    "NC_002082.1": "Hylobates lar",
}

carpeta = ROOT / "genbank"
carpeta.mkdir(exist_ok=True)
for acceso, especie in ACCESOS.items():
    ruta = carpeta / f"sequence_{acceso}.gb"
    if ruta.exists() and ruta.stat().st_size > 0:
        print(f"{acceso} ({especie}): ya descargado")
        continue
    with Entrez.efetch(db="nucleotide", id=acceso, rettype="gbwithparts", retmode="text") as h:
        ruta.write_text(h.read(), encoding="utf-8")
    print(f"{acceso} ({especie}): descargado en {ruta}")
