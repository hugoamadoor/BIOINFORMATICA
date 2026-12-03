"""Ejercicio 3: proteínas célebres contra el genoma humano (BLAST local, una sola ejecución).

Uso:
    python preparar_bd.py genoma        # una vez: descarga el genoma humano y crea la base de datos
    python ej3_genoma_humano.py

Proteínas elegidas (las mismas de la Hoja 1), de UniProtKB/Swiss-Prot:
  - Hemoglobina, subunidad beta (P68871)
  - Mioglobina (P02144)
  - Colágeno tipo I, cadena alfa-1 (P02452)

Búsqueda: tblastn. Las consultas son proteínas y la base de datos es ADN (el genoma), así que
tblastn traduce el genoma en sus 6 marcos de lectura y compara cada proteína con esas
traducciones. Las tres proteínas se meten en un único FASTA y BLAST se lanza UNA SOLA VEZ:
BLAST procesa cada secuencia del FASTA como una consulta distinta y devuelve un resultado
por proteína en el mismo XML.

Como los genes humanos tienen intrones, cada gen aparece "troceado": cada exón es un HSP
(un alineamiento local) distinto sobre el mismo cromosoma.
"""
import argparse
import os
import subprocess

from Bio import SearchIO, SeqIO

from comun import CARPETA_RESULTADOS, blast_local, descargar_uniprot, ejecutable, medidas, ruta_resultado
from preparar_bd import BD_GENOMA

PROTEINAS = {
    "P68871": {"nombre": "Hemoglobina beta", "gen": "HBB", "cromosoma": "11", "banda": "11p15.4",
               "funcion": "transporta el oxígeno en los glóbulos rojos (tetrámero de 2 cadenas alfa y 2 beta)",
               "curiosidad": "el cambio Glu6Val produce la anemia falciforme"},
    "P02144": {"nombre": "Mioglobina", "gen": "MB", "cromosoma": "22", "banda": "22q12.3",
               "funcion": "almacena oxígeno en el músculo",
               "curiosidad": "primera proteína con estructura 3D resuelta por rayos X (Kendrew, 1958)"},
    "P02452": {"nombre": "Colágeno I alfa-1", "gen": "COL1A1", "cromosoma": "17", "banda": "17q21.33",
               "funcion": "proteína estructural de piel, hueso y tendones (triple hélice)",
               "curiosidad": "repite el patrón Gly-X-Y; sus mutaciones causan osteogénesis imperfecta"},
}
IDENTIDAD_EXON = 80.0      # % mínimo de identidad (los HSP pueden alargarse un poco por el intrón y bajar la identidad)
VENTANA = 200_000          # bases alrededor del mejor HSP en las que se buscan los demás exones
LONGITUD_MIN = 12          # aminoácidos mínimos del HSP (los más cortos pueden ser coincidencias por azar)
SOLAPE_MAX = 20            # aminoácidos que pueden compartir dos exones (los HSP se alargan un poco en los bordes)


def preparar_consulta():
    """Descarga los 3 FASTA de UniProt y los junta en un único fichero de consulta."""
    registros = [SeqIO.read(descargar_uniprot(acceso), "fasta") for acceso in PROTEINAS]
    ruta = ruta_resultado("ej3_proteinas_celebres.fasta")
    SeqIO.write(registros, ruta, "fasta")
    return ruta, registros


def cromosoma(hit):
    """Nombre del cromosoma. Con -parse_seqids el id es '11'; sin él, va al principio de la descripción."""
    return hit.description.split()[0] if hit.id.startswith(("gnl|", "BL_ORD_ID")) else hit.id


def identidad(hsp):
    return 100 * hsp.ident_num / hsp.aln_span


def exones_del_gen(hit):
    """Exones del propio gen en un cromosoma, ordenados según la proteína.

    Se cogen los HSPs con alta identidad, cerca del mejor y en la misma hebra, de mayor a menor
    puntuación, sin repetir la misma parte de la proteína. Así, si un gen parecido que está al
    lado (por ejemplo HBD junto a HBB) cubre la misma parte de la proteína con menos puntuación,
    se descarta: ese trozo ya lo explica un exón del gen de verdad.
    """
    candidatos = [h for h in hit.hsps if identidad(h) >= IDENTIDAD_EXON and h.aln_span >= LONGITUD_MIN]
    if not candidatos:
        return []
    mejor = max(candidatos, key=lambda h: h.bitscore)
    elegidos = []
    for h in sorted(candidatos, key=lambda h: h.bitscore, reverse=True):
        misma_zona = abs(h.hit_start - mejor.hit_start) <= VENTANA and (h.hit_frame > 0) == (mejor.hit_frame > 0)
        solapa = any(min(h.query_end, e.query_end) - max(h.query_start, e.query_start) > SOLAPE_MAX
                     or min(h.hit_end, e.hit_end) > max(h.hit_start, e.hit_start)  # mismo trozo de genoma
                     for e in elegidos)
        if misma_zona and not solapa:
            elegidos.append(h)
    return en_orden(sorted(elegidos, key=lambda h: h.query_start))


def en_orden(exones):
    """Quita los HSPs que rompen el orden del gen.

    En el gen, los exones aparecen en el mismo orden que la parte de la proteína que codifican
    (al revés si el gen está en la hebra complementaria). Un HSP fuera de ese orden es una
    coincidencia con otra zona repetida (pasa con las repeticiones Gly-X-Y del colágeno).
    Se conserva la secuencia ordenada más larga (subsecuencia creciente más larga).
    """
    if len(exones) < 3:
        return exones
    signo = 1 if exones[0].hit_frame > 0 else -1
    posiciones = [signo * h.hit_start for h in exones]
    mejor, previo = [1] * len(exones), [-1] * len(exones)
    for i in range(len(exones)):
        for j in range(i):
            if posiciones[j] < posiciones[i] and mejor[j] + 1 > mejor[i]:
                mejor[i], previo[i] = mejor[j] + 1, j
    i = max(range(len(exones)), key=lambda k: mejor[k])
    orden = []
    while i != -1:
        orden.append(exones[i])
        i = previo[i]
    return orden[::-1]


def cromosoma_del_gen(resultado):
    """El cromosoma donde los exones cubren más proteína (el gen de verdad, no un pariente con un HSP largo)."""
    def cubiertos(hit):
        return len(set().union(set(), *(range(h.query_start, h.query_end) for h in exones_del_gen(hit))))
    return max(resultado, key=lambda hit: (cubiertos(hit), hit[0].bitscore))


def analizar(resultado):
    acceso = resultado.id.split("|")[1] if "|" in resultado.id else resultado.id
    info = PROTEINAS.get(acceso, {})
    print("=" * 90)
    print(f"{info.get('nombre', acceso)}  ·  gen {info.get('gen', '?')}  ·  UniProt {acceso}  ·  {resultado.seq_len} aa")
    print("=" * 90)
    if info:
        print(f"Función: {info['funcion']}\nDato curioso: {info['curiosidad']}")
        print(f"Localización conocida del gen: cromosoma {info['cromosoma']} (banda {info['banda']})\n")
    if len(resultado) == 0:
        print("Sin resultados en el genoma.\n")
        return

    print("Cromosomas con coincidencias (mejor HSP de cada uno):")
    print(f"  {'Cromosoma':<12}{'HSPs':>6}{'Posición (Mb)':>15}{'Ident.%':>9}{'E-value':>11}{'Bits':>9}")
    for hit in resultado[:10]:
        m = medidas(resultado, hit, hit[0])
        print(f"  {cromosoma(hit):<12}{len(hit.hsps):>6}{hit[0].hit_start / 1e6:>15.2f}{m['identidad_%']:>9.1f}"
              f"{m['evalue']:>11.1e}{m['bitscore']:>9.1f}")

    mejor = cromosoma_del_gen(resultado)
    exones = exones_del_gen(mejor)
    print(f"\nEl gen está en el cromosoma {cromosoma(mejor)}"
          + (f" (coincide con lo esperado: {info['cromosoma']})" if info and cromosoma(mejor) == info["cromosoma"] else ""))
    if exones:
        inicio = min(h.hit_start for h in exones) + 1
        fin = max(h.hit_end for h in exones)
        cubiertos = len(set().union(*(range(h.query_start, h.query_end) for h in exones)))
        hebra = "directa (+)" if exones[0].hit_frame > 0 else "complementaria (-)"
        print(f"Exones del gen encontrados: {len(exones)} (HSPs con ≥ {IDENTIDAD_EXON:.0f} % de identidad, "
              "sin repetir la misma parte de la proteína)")
        print(f"Región: cromosoma {cromosoma(mejor)}:{inicio:,}-{fin:,} ({(fin - inicio + 1) / 1000:.1f} kb), "
              f"hebra {hebra}".replace(",", "."))
        print(f"Los exones cubren {cubiertos} de los {resultado.seq_len} aminoácidos de la proteína "
              f"({100 * cubiertos / resultado.seq_len:.0f} %).")
        print(f"\n  {'Exón':>4}  {'Aminoácidos':<13}{'Posición en el cromosoma':<28}{'Ident.%':>8}{'E-value':>11}")
        for i, h in enumerate(exones, 1):
            posicion = f"{h.hit_start + 1:,}-{h.hit_end:,}".replace(",", ".")
            print(f"  {i:>4}  {f'{h.query_start + 1}-{h.query_end}':<13}{posicion:<28}"
                  f"{identidad(h):>8.1f}{h.evalue:>11.1e}")
    otros = [h for h in mejor.hsps if h not in exones]
    if otros:
        print(f"\nOtros {len(otros)} HSPs en el mismo cromosoma: genes parecidos (parálogos) o trozos repetitivos.")
    if resultado[0] is not mejor:
        print(f"Ojo: el HSP con más puntuación está en el cromosoma {cromosoma(resultado[0])}, pero allí no está "
              "el gen: es un gen pariente (parálogo) que se parece en un trozo largo.")
    print()


MARGEN = 60_000  # bases a cada lado del gen que se extraen para la búsqueda en detalle


def detalle_region(resultado, registro):
    """Segunda fase (aportación): buscar los exones solo en la región del gen.

    En el genoma entero, un exón de 15-20 aminoácidos no llega a un E-value significativo
    (el espacio de búsqueda es enorme) y el filtro de baja complejidad (SEG) tapa las
    repeticiones Gly-X-Y del colágeno. Una vez que BLAST ha dicho dónde está el gen, se
    extrae esa región con blastdbcmd y se vuelve a buscar la proteína solo ahí, sin SEG y sin
    huecos (-ungapped): así un alineamiento no puede "saltar" un intrón y cada exón sale aparte.
    """
    acceso = resultado.id.split("|")[1] if "|" in resultado.id else resultado.id
    hit = cromosoma_del_gen(resultado)
    zona = exones_del_gen(hit) or [hit[0]]
    crom = cromosoma(hit)
    inicio = max(1, min(h.hit_start for h in zona) + 1 - MARGEN)
    fin = max(h.hit_end for h in zona) + MARGEN

    carpeta_bd, nombre_bd = os.path.split(BD_GENOMA)
    region = f"ej3_region_{acceso}.fasta"
    consulta = f"ej3_consulta_{acceso}.fasta"
    salida = f"ej3_detalle_{acceso}.xml"
    subprocess.run([ejecutable("blastdbcmd"), "-db", nombre_bd, "-entry", f"lcl|{crom}", "-range", f"{inicio}-{fin}",
                    "-out", os.path.join(CARPETA_RESULTADOS, region)], cwd=carpeta_bd, check=True)
    SeqIO.write(registro, ruta_resultado(consulta), "fasta")
    subprocess.run([ejecutable("tblastn"), "-query", consulta, "-subject", region, "-seg", "no", "-ungapped", "-comp_based_stats", "F", "-evalue", "1e-3",
                    "-outfmt", "5", "-out", salida], cwd=CARPETA_RESULTADOS, check=True)

    detalle = SearchIO.read(ruta_resultado(salida), "blast-xml")
    exones = exones_del_gen(detalle[0]) if len(detalle) else []
    cubiertos = len(set().union(set(), *(range(h.query_start, h.query_end) for h in exones)))
    zona_texto = f"{crom}:{inicio:,}-{fin:,}".replace(",", ".")
    print(f"{PROTEINAS.get(acceso, {}).get('gen', acceso)}: región cromosoma {zona_texto} ({(fin - inicio) / 1000:.0f} kb)"
          f" -> {len(exones)} exones, que cubren {cubiertos} de {len(registro.seq)} aminoácidos "
          f"({100 * cubiertos / len(registro.seq):.0f} %)")
    return exones, inicio


def main():
    p = argparse.ArgumentParser(description="tblastn de tres proteínas contra el genoma humano local")
    p.add_argument("--repetir", action="store_true", help="volver a lanzar BLAST aunque haya resultado guardado")
    p.add_argument("--detalle", action="store_true",
                   help="aportación: buscar después los exones en la región de cada gen (sin filtro SEG)")
    a = p.parse_args()

    consulta, registros = preparar_consulta()
    print(f"Fichero de consulta con {len(registros)} proteínas: {consulta}")
    for r in registros:
        print(f"  {r.description} ({len(r.seq)} aa)")
    print()

    # Una sola ejecución de BLAST para las tres proteínas
    ruta = blast_local("tblastn", consulta, BD_GENOMA, "ej3_tblastn_genoma.xml", repetir=a.repetir,
                       opciones=["-evalue", "1e-3", "-max_target_seqs", "10"])

    print("\nBLAST se ha lanzado una sola vez; el XML tiene un resultado por proteína:\n")
    resultados = list(SearchIO.parse(ruta, "blast-xml"))
    for resultado in resultados:
        analizar(resultado)

    if a.detalle:
        print("=" * 90)
        print("APORTACIÓN: exones buscados solo en la región de cada gen (blastdbcmd + tblastn sin SEG ni huecos)")
        print("=" * 90)
        for resultado, registro in zip(resultados, registros):
            exones, inicio = detalle_region(resultado, registro)
            for i, h in enumerate(exones, 1):
                posicion = f"{inicio + h.hit_start:,}-{inicio + h.hit_end - 1:,}".replace(",", ".")
                print(f"  {i:>3}  aa {h.query_start + 1:>4}-{h.query_end:<5} {posicion:<24}{identidad(h):6.1f} %")
            print()


if __name__ == "__main__":
    main()
