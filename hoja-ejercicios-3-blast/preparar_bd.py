"""Descarga y prepara las bases de datos locales de BLAST.

Uso:
    python preparar_bd.py 16s         # 16S_ribosomal_RNA del NCBI (unos 70 MB), para el ejercicio 1
    python preparar_bd.py swissprot   # Swiss-Prot del NCBI (unos 300 MB), para el ejercicio 2 en local
    python preparar_bd.py genoma      # genoma humano GRCh38 (unos 900 MB comprimido), para el ejercicio 3

- 16s y swissprot: el NCBI ya las da formateadas para BLAST. Solo hay que descargar el
  .tar.gz, comprobar que no se ha corrompido (md5) y descomprimirlo.
- genoma: se descarga el ensamblaje primario de GRCh38 de Ensembl en FASTA (los 24 cromosomas
  más el ADN mitocondrial y algunos fragmentos sin colocar, sin las versiones alternativas
  de algunas regiones, que harían salir cada gen repetido) y se convierte en base de datos
  con makeblastdb. Ocupa unos 900 MB comprimido y unos 3-4 GB ya formateado.

Todo se guarda en bases_datos/, que no se sube a GitHub por su tamaño.
"""
import argparse
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request

from comun import CARPETA_BD, ejecutable

URL_NCBI_DB = "https://ftp.ncbi.nlm.nih.gov/blast/db/{}.tar.gz"
URL_GENOMA = ("https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/"
              "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz")
BD_16S = os.path.join(CARPETA_BD, "16S", "16S_ribosomal_RNA")
BD_SWISSPROT = os.path.join(CARPETA_BD, "swissprot", "swissprot")
BD_GENOMA = os.path.join(CARPETA_BD, "genoma_humano", "GRCh38")


def descargar(url, destino):
    """Descarga un fichero mostrando el progreso. Usa un .parcial para no dejar ficheros a medias."""
    if os.path.exists(destino):
        print(f"(Ya descargado: {destino})")
        return destino
    os.makedirs(os.path.dirname(destino), exist_ok=True)
    parcial = destino + ".parcial"
    print(f"Descargando {url}")
    with urllib.request.urlopen(url, timeout=60) as respuesta, open(parcial, "wb") as salida:
        total = int(respuesta.headers.get("Content-Length", 0))
        leido, siguiente_aviso, inicio = 0, 0, time.time()
        while True:
            bloque = respuesta.read(1 << 20)
            if not bloque:
                break
            salida.write(bloque)
            leido += len(bloque)
            if total and leido / total >= siguiente_aviso:
                print(f"  {100 * leido / total:5.1f} %  ({leido / 1e6:,.0f} de {total / 1e6:,.0f} MB, "
                      f"{time.time() - inicio:,.0f} s)", flush=True)
                siguiente_aviso += 0.05
    os.replace(parcial, destino)
    return destino


def comprobar_md5(fichero, url_md5):
    with urllib.request.urlopen(url_md5, timeout=60) as respuesta:
        esperado = respuesta.read().decode().split()[0]
    md5 = hashlib.md5()
    with open(fichero, "rb") as f:
        for bloque in iter(lambda: f.read(1 << 20), b""):
            md5.update(bloque)
    if md5.hexdigest() != esperado:
        os.remove(fichero)
        raise SystemExit("La descarga está corrupta (md5 distinto) y se ha borrado. Vuelve a ejecutar el script.")
    print("  md5 correcto")


def info_bd(base_datos, tipo="nucl"):
    """Resumen de una base de datos de BLAST (nº de secuencias y de letras) con blastdbcmd."""
    carpeta, nombre = os.path.split(base_datos)
    try:
        salida = subprocess.run([ejecutable("blastdbcmd"), "-db", nombre, "-dbtype", tipo, "-info"], cwd=carpeta,
                                capture_output=True, text=True, check=True).stdout
        print("\n".join("  " + linea.strip() for linea in salida.splitlines()[:4] if linea.strip()))
    except (subprocess.CalledProcessError, SystemExit):
        print("  (no se ha podido leer: la base de datos podría estar incompleta)")


def preparar_ncbi(nombre, base_datos, tipo):
    """Descarga una base de datos ya formateada del NCBI (16S_ribosomal_RNA, swissprot...)."""
    carpeta = os.path.dirname(base_datos)
    extension = ".nsq" if tipo == "nucl" else ".psq"
    if os.path.exists(base_datos + extension) or os.path.exists(base_datos + extension[:2] + "al"):
        print(f"La base de datos {nombre} ya está preparada en {carpeta}")
        info_bd(base_datos, tipo)
        return
    url = URL_NCBI_DB.format(nombre)
    comprimido = descargar(url, os.path.join(carpeta, f"{nombre}.tar.gz"))
    comprobar_md5(comprimido, url + ".md5")
    print("Descomprimiendo...")
    with tarfile.open(comprimido) as tar:
        tar.extractall(carpeta, filter="data") if sys.version_info >= (3, 12) else tar.extractall(carpeta)
    os.remove(comprimido)
    print(f"Base de datos {nombre} lista en {carpeta}")
    info_bd(base_datos, tipo)


def preparar_genoma():
    carpeta = os.path.dirname(BD_GENOMA)
    if any(os.path.exists(BD_GENOMA + ext) for ext in (".nal", ".nsq", ".00.nsq")):
        print(f"El genoma humano ya está preparado en {carpeta}")
        info_bd(BD_GENOMA)
        if os.path.exists(os.path.join(carpeta, os.path.basename(URL_GENOMA)[:-3])):
            print("  El FASTA descomprimido (3 GB) ya no hace falta: puedes borrarlo desde el Finder.")
        return
    makeblastdb = ejecutable("makeblastdb")
    fasta_gz = descargar(URL_GENOMA, os.path.join(carpeta, os.path.basename(URL_GENOMA)))
    fasta = fasta_gz[:-3]
    if not os.path.exists(fasta):
        print("Descomprimiendo el FASTA (unos 3 GB)...")
        with gzip.open(fasta_gz, "rb") as origen, open(fasta + ".parcial", "wb") as destino:
            shutil.copyfileobj(origen, destino, 1 << 24)
        os.replace(fasta + ".parcial", fasta)
    print("Creando la base de datos con makeblastdb (puede tardar 10-20 minutos)...")
    inicio = time.time()
    # Rutas relativas y cwd en la carpeta: makeblastdb, como blastn, se lía con los espacios de las rutas
    subprocess.run([makeblastdb, "-in", os.path.basename(fasta), "-dbtype", "nucl", "-parse_seqids",
                    "-title", "Genoma humano GRCh38 (Ensembl, ensamblaje primario)",
                    "-out", os.path.basename(BD_GENOMA)], check=True, cwd=carpeta)
    os.remove(fasta)  # el FASTA sin comprimir ya no hace falta: la base de datos tiene la secuencia
    print(f"Genoma humano listo en {carpeta} ({(time.time() - inicio) / 60:.0f} min)")
    info_bd(BD_GENOMA)


def main():
    p = argparse.ArgumentParser(description="Prepara las bases de datos locales de BLAST")
    p.add_argument("cual", choices=["16s", "swissprot", "genoma"])
    a = p.parse_args()
    if a.cual == "16s":
        preparar_ncbi("16S_ribosomal_RNA", BD_16S, "nucl")
    elif a.cual == "swissprot":
        preparar_ncbi("swissprot", BD_SWISSPROT, "prot")
    else:
        preparar_genoma()


if __name__ == "__main__":
    main()
