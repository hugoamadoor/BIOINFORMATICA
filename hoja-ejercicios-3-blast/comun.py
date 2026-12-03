"""Funciones compartidas: BLAST online (NCBIWWW.qblast), BLAST local (subprocess) y lectura de resultados.

Todos los resultados se guardan en resultados/ como XML. Si el XML ya existe, no se vuelve a
lanzar la búsqueda: así no se repiten peticiones al NCBI (es un servicio gratuito y limita el uso).
"""
import os
import re
import shutil
import subprocess
import threading
import time
import warnings
import urllib.request

from Bio import Entrez, SearchIO
from Bio.Blast import NCBIWWW

# El NCBI pide identificarse con un correo. Defínelo con: export NCBI_EMAIL=tu_correo@ulpgc.es
CORREO = os.environ.get("NCBI_EMAIL", "alumno.0000@ulpgc.es")
NCBIWWW.email = CORREO
Entrez.email = CORREO

CARPETA = os.path.dirname(os.path.abspath(__file__))
CARPETA_RESULTADOS = os.path.join(CARPETA, "resultados")
CARPETA_BD = os.path.join(CARPETA, "bases_datos")
os.makedirs(CARPETA_RESULTADOS, exist_ok=True)


def usar_certificados_del_sistema():
    """Evita errores de certificado HTTPS en redes con antivirus o proxy (si truststore está instalado)."""
    try:
        import truststore
        truststore.inject_into_ssl()
    except ImportError:
        pass


usar_certificados_del_sistema()


def ruta_resultado(nombre):
    return os.path.join(CARPETA_RESULTADOS, nombre)


def hay_resultado(ruta):
    """True si ya hay un resultado guardado (un fichero vacío no cuenta: es de una ejecución que falló)."""
    return os.path.exists(ruta) and os.path.getsize(ruta) > 0


# ------------------------------------------------------------------ BLAST online

AVISO_CADA = 60  # segundos entre los mensajes de "esperando al NCBI"


class TiempoAgotado(Exception):
    """El NCBI no ha devuelto el resultado en el tiempo máximo de espera."""


def _qblast_con_limite(programa, base_datos, secuencia, espera_max, parametros):
    """NCBIWWW.qblast con un tiempo máximo. qblast no tiene límite propio: si el NCBI deja la
    búsqueda en cola, se queda esperando para siempre. Aquí se lanza en un hilo aparte y, si no
    termina a tiempo, se abandona."""
    salida = {}

    def tarea():
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")  # el aviso "taking longer than 10 minutes" lo damos nosotros
                respuesta = NCBIWWW.qblast(programa, base_datos, secuencia, **parametros)
                salida["texto"] = respuesta.read()
                respuesta.close()
        except Exception as error:  # se pasa al hilo principal
            salida["error"] = error

    hilo = threading.Thread(target=tarea, daemon=True)
    hilo.start()
    inicio = time.time()
    while hilo.is_alive():
        hilo.join(AVISO_CADA)
        if hilo.is_alive():
            minutos = (time.time() - inicio) / 60
            if time.time() - inicio >= espera_max:
                raise TiempoAgotado(f"sin respuesta del NCBI tras {minutos:.0f} minutos")
            print(f"  ... esperando al NCBI ({minutos:.0f} min)", flush=True)
    if "error" in salida:
        raise salida["error"]
    return salida["texto"]


def blast_online(programa, base_datos, secuencia, nombre_xml, repetir=False, espera_max=15 * 60, **parametros):
    """Lanza BLAST en los servidores del NCBI y guarda el XML en resultados/.

    Si el XML ya existe (y no se pide repetir), se reutiliza sin volver a consultar al NCBI.
    Si el NCBI tarda más de espera_max segundos, se lanza TiempoAgotado.
    """
    ruta = ruta_resultado(nombre_xml)
    if hay_resultado(ruta) and not repetir:
        print(f"(Usando el resultado guardado en {ruta})")
        return ruta
    print(f"Enviando {programa} contra '{base_datos}' a los servidores del NCBI...")
    print(f"  (normalmente tarda entre unos segundos y pocos minutos; se espera como mucho {espera_max // 60} min)")
    inicio = time.time()
    for intento in (1, 2):
        try:
            texto = _qblast_con_limite(programa, base_datos, str(secuencia), espera_max, parametros)
            break
        except (ValueError, TiempoAgotado):
            raise  # error devuelto por el NCBI o demasiada espera: lo decide quien llama
        except OSError as error:
            if intento == 2:
                raise SystemExit(f"No se ha podido contactar con el NCBI ({error}). Comprueba la conexión "
                                 "a Internet e inténtalo más tarde.")
            print(f"  Error de red ({error}). Reintento en 30 s...")
            time.sleep(30)
    with open(ruta, "w", encoding="utf-8") as f:
        f.write(texto)
    print(f"Respuesta recibida en {time.time() - inicio:.0f} s y guardada en {ruta}")
    return ruta


# ------------------------------------------------------------------ BLAST local

def ejecutable(programa):
    """Ruta del programa de BLAST+ (blastn, tblastn...). Busca en el PATH o en la variable BLAST_BIN."""
    carpeta = os.environ.get("BLAST_BIN")
    if carpeta and os.path.exists(os.path.join(carpeta, programa)):
        return os.path.join(carpeta, programa)
    ruta = shutil.which(programa)
    if ruta is None:
        raise SystemExit(f"No se encuentra '{programa}'. Instala BLAST+ (mira el README) o indica su carpeta "
                         "con: export BLAST_BIN=/ruta/a/ncbi-blast/bin")
    return ruta


def blast_local(programa, fichero_consulta, base_datos, nombre_xml, repetir=False, opciones=()):
    """Lanza BLAST+ en el ordenador con subprocess y guarda el resultado en XML (-outfmt 5)."""
    ruta = ruta_resultado(nombre_xml)
    if hay_resultado(ruta) and not repetir:
        print(f"(Usando el resultado guardado en {ruta})")
        return ruta
    if not any(os.path.exists(base_datos + ext) for ext in (".nal", ".pal", ".nin", ".pin", ".nsq", ".psq", ".00.nin")):
        raise SystemExit(f"No se encuentra la base de datos {base_datos}. Ejecuta antes preparar_bd.py (mira el README).")
    # BLAST interpreta los espacios de -db como varias bases de datos ("ULPGC U KNOW" -> "ULPGC", "U"...).
    # Por eso se ejecuta desde la carpeta de la base de datos y se le pasa solo su nombre.
    carpeta_bd, nombre_bd = os.path.split(os.path.abspath(base_datos))
    comando = [ejecutable(programa), "-query", os.path.abspath(fichero_consulta), "-db", nombre_bd,
               "-out", os.path.abspath(ruta), "-outfmt", "5", "-num_threads", str(os.cpu_count() or 4), *opciones]
    print("Ejecutando en local:", " ".join(os.path.basename(c) if os.path.isabs(c) else c for c in comando))
    inicio = time.time()
    try:
        subprocess.run(comando, check=True, cwd=carpeta_bd)
    except subprocess.CalledProcessError:
        if os.path.exists(ruta):
            os.remove(ruta)  # no dejar un XML vacío que luego se tome por un resultado
        raise SystemExit(f"{programa} ha terminado con error (mira el mensaje de BLAST justo encima).")
    print(f"Terminado en {time.time() - inicio:.0f} s. Resultado en {ruta}")
    return ruta


# ------------------------------------------------------------------ lectura de resultados

def especie(descripcion):
    """Especie que aparece entre corchetes al final de una descripción del NCBI: '... [Homo sapiens]'."""
    encontrada = re.search(r"\[([^\[\]]+)\]\s*$", descripcion)
    return encontrada.group(1) if encontrada else ""


def organismo_ncbi(acceso, db="protein"):
    """Organismo de un registro del NCBI (para cuando la descripción no lo trae entre corchetes)."""
    try:
        with Entrez.esummary(db=db, id=acceso) as handle:
            resumen = Entrez.read(handle)[0]
        return resumen.get("Organism", "") or especie(resumen.get("Title", ""))
    except Exception:  # si falla, simplemente no se muestra
        return ""


def medidas(resultado, hit, hsp):
    """Identidad, coberturas, E-value y bit-score del HSP, como en las diapositivas de la sesión 4."""
    return {
        "identidad_%": 100 * hsp.ident_num / hsp.aln_span,
        "cobertura_query_%": 100 * hsp.query_span / resultado.seq_len,
        "cobertura_subject_%": 100 * hsp.hit_span / hit.seq_len,
        "huecos": hsp.gap_num or 0,
        "evalue": hsp.evalue,
        "bitscore": hsp.bitscore,
    }


def imprimir_hits(resultado, cuantos=10, ancho=60):
    """Tabla con los mejores hits: nº, código, descripción, identidad, coberturas, E-value y bit-score."""
    print(f"{'Nº':>3}  {'Código':<16}{'Descripción':<{ancho}}{'Ident.%':>8}{'Cob.Q%':>8}{'Cob.S%':>8}"
          f"{'E-value':>11}{'Bits':>8}")
    for i, hit in enumerate(resultado[:cuantos], 1):
        m = medidas(resultado, hit, hit[0])
        descripcion = hit.description if len(hit.description) <= ancho - 2 else hit.description[:ancho - 5] + "..."
        print(f"{i:>3}  {hit.id[:15]:<16}{descripcion:<{ancho}}{m['identidad_%']:>8.1f}{m['cobertura_query_%']:>8.1f}"
              f"{m['cobertura_subject_%']:>8.1f}{m['evalue']:>11.1e}{m['bitscore']:>8.1f}")


def imprimir_alineamiento(hsp, ancho=70):
    """Muestra el HSP en bloques: consulta, línea de coincidencias y secuencia encontrada."""
    consulta, sujeto = str(hsp.query.seq), str(hsp.hit.seq)
    coincidencias = hsp.aln_annotation.get("similarity", "")
    for i in range(0, len(consulta), ancho):
        print(f"  Query  {consulta[i:i + ancho]}")
        print(f"         {coincidencias[i:i + ancho]}")
        print(f"  Sbjct  {sujeto[i:i + ancho]}\n")


def leer(ruta):
    return SearchIO.read(ruta, "blast-xml")


def descargar_uniprot(acceso):
    """FASTA de una proteína de UniProt (con copia en resultados/)."""
    ruta = ruta_resultado(f"{acceso}.fasta")
    if not os.path.exists(ruta):
        print(f"Descargando {acceso} de UniProt...")
        with urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acceso}.fasta", timeout=30) as r:
            texto = r.read().decode()
        with open(ruta, "w", encoding="utf-8") as f:
            f.write(texto)
    return ruta
