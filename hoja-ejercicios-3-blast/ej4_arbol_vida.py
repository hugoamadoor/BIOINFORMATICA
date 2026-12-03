"""Ejercicio 4: el árbol de la vida. Evolución de la hemoglobina alfa en los vertebrados.

Uso:
    python ej4_arbol_vida.py            # blastp online contra nr
    python ej4_arbol_vida.py --local    # blastp local contra Swiss-Prot (si el NCBI no responde)

1. Se descarga de UniProt la hemoglobina alfa humana (P69905, 142 aminoácidos).
2. blastp (proteína contra proteína) online contra nr, la base de datos de proteínas no
   redundante del NCBI (todas las proteínas conocidas).
3. Se imprimen los 10 mejores resultados (no solo el primero) y se comentan.

Aportación adicional: en la misma búsqueda se piden 250 resultados y se muestra el mejor de
cada especie distinta. Así se ve la evolución en los vertebrados aunque los 10 primeros
estén ocupados por copias casi idénticas de primates.
"""
import argparse
import os

from Bio import SeqIO

from comun import (TiempoAgotado, blast_local, blast_online, descargar_uniprot, especie, imprimir_hits, leer, medidas,
                   ruta_resultado)
from preparar_bd import BD_SWISSPROT

ACCESO = "P69905"   # hemoglobina alfa humana (HBA1)
CUANTOS = 10
PEDIDOS = 250       # resultados que se piden al NCBI (para la aportación por especies)


def mejor_por_especie(resultado):
    """Primer hit (el de más puntuación) de cada especie distinta, en orden de puntuación."""
    vistas, lista = set(), []
    for hit in resultado:
        nombre = especie(hit.description)
        if nombre and nombre not in vistas:
            vistas.add(nombre)
            lista.append((nombre, hit))
    return lista


def main():
    p = argparse.ArgumentParser(description="blastp de la hemoglobina alfa humana contra nr")
    p.add_argument("--repetir", action="store_true", help="volver a lanzar BLAST aunque haya resultado guardado")
    p.add_argument("--local", action="store_true", help="blastp local contra Swiss-Prot en vez de nr online")
    a = p.parse_args()

    registro = SeqIO.read(descargar_uniprot(ACCESO), "fasta")
    print(f"Consulta: {registro.description} ({len(registro.seq)} aa)\n")

    donde, ruta = "nr", None
    if not a.local:
        try:
            ruta = blast_online("blastp", "nr", registro.seq, "ej4_blastp_nr.xml", repetir=a.repetir,
                                espera_max=30 * 60, hitlist_size=PEDIDOS)
        except TiempoAgotado as error:
            print(f"\nNo ha terminado la búsqueda en nr ({error}).")
            print("Plan B: lanzar la misma búsqueda en la web del NCBI (blastp, base de datos nr, 250 resultados),")
            print(f"descargar el resultado en XML y guardarlo como {ruta_resultado('ej4_blastp_nr.xml')}")
            print("El script lo usará en la siguiente ejecución.\n")
    if ruta is None:
        if not (os.path.exists(BD_SWISSPROT + ".psq") or os.path.exists(BD_SWISSPROT + ".pal")):
            raise SystemExit("Plan C (local): python preparar_bd.py swissprot  y después  python ej4_arbol_vida.py --local")
        print("Plan C: blastp local contra Swiss-Prot (ya descargada).\n")
        consulta = ruta_resultado("ej4_consulta.fasta")
        SeqIO.write(registro, consulta, "fasta")
        ruta = blast_local("blastp", consulta, BD_SWISSPROT, "ej4_blastp_swissprot_local.xml", repetir=a.repetir,
                           opciones=["-max_target_seqs", str(PEDIDOS)])
        donde = "Swiss-Prot (local)"
    resultado = leer(ruta)
    print(f"\nblastp contra {donde}: {len(resultado)} proteínas recibidas\n")

    print(f"LOS {CUANTOS} MEJORES RESULTADOS")
    imprimir_hits(resultado, cuantos=CUANTOS, ancho=70)
    especies_top = [especie(h.description) or "?" for h in resultado[:CUANTOS]]
    print("\nEspecies de los 10 mejores: " + ", ".join(especies_top))
    identicos = sum(1 for h in resultado[:CUANTOS] if h[0].ident_num == len(registro.seq))
    print(f"Secuencias 100 % idénticas a la consulta entre los 10 primeros: {identicos}")

    print("\nAPORTACIÓN: el mejor resultado de cada especie (primeras 20 especies distintas)")
    print(f"{'Nº':>3}  {'Especie':<38}{'Ident.%':>8}{'Cob.Q%':>8}{'E-value':>11}{'Bits':>8}")
    lista = mejor_por_especie(resultado)
    for i, (nombre, hit) in enumerate(lista[:20], 1):
        m = medidas(resultado, hit, hit[0])
        print(f"{i:>3}  {nombre[:37]:<38}{m['identidad_%']:>8.1f}{m['cobertura_query_%']:>8.1f}"
              f"{m['evalue']:>11.1e}{m['bitscore']:>8.1f}")
    if lista:
        nombre, hit = lista[-1]
        m = medidas(resultado, hit, hit[0])
        print(f"\nLa especie con menos parecido entre los {len(resultado)} resultados: {nombre} "
              f"({m['identidad_%']:.1f} % de identidad, E-value {m['evalue']:.1e})")


if __name__ == "__main__":
    main()
