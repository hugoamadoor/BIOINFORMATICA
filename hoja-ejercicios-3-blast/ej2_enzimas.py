"""Ejercicio 2: la caza de enzimas industriales.

Uso:
    python ej2_enzimas.py                 # blastx online contra Swiss-Prot
    python ej2_enzimas.py --bd nr         # contra nr (más grande y más lento)
    python ej2_enzimas.py --local         # blastx local (antes: python preparar_bd.py swissprot)

Tenemos ADN de una bacteria de un géiser, pero no sabemos qué gen es, ni en qué dirección se
lee (hebra directa o complementaria), ni en qué marco de lectura (empezando en la 1.ª, 2.ª o
3.ª base). Eso da 6 traducciones posibles (los 6 marcos de lectura).

Por eso se usa blastx: traduce la secuencia de ADN en los 6 marcos y compara cada traducción
con una base de datos de PROTEÍNAS. Buscar el ADN directamente (blastn) sería peor: las
proteínas cambian más despacio que el ADN (varios codones dan el mismo aminoácido), así que
a nivel de proteína se detectan parecidos que a nivel de ADN se perderían.

Base de datos: Swiss-Prot, la parte revisada de UniProt (proteínas con nombre y función
comprobados), para que el nombre de la proteína sea fiable. Con --bd nr se busca en todas.
Si la búsqueda online no termina en 10 minutos (el NCBI a veces deja las peticiones en cola),
se usa la copia local de Swiss-Prot, igual que en el ejemplo de clase (blastx local).
"""
import argparse
import os

from Bio.Seq import Seq

from comun import (TiempoAgotado, blast_local, blast_online, especie, imprimir_alineamiento, imprimir_hits, leer,
                   medidas, organismo_ncbi, ruta_resultado)
from preparar_bd import BD_SWISSPROT

ADN_GEISER = "CTCTCCTGGGACCTGGCCAAGGTGCGCACCGACCTGCCCCTGGAGGTGGACTTCGCCAAAAGGCGGGAGC"


def seis_marcos(adn):
    """Las 6 traducciones posibles: marcos +1, +2, +3 (hebra directa) y -1, -2, -3 (complementaria)."""
    marcos = {}
    for hebra, secuencia in (("+", adn), ("-", adn.reverse_complement())):
        for desfase in range(3):
            trozo = secuencia[desfase:]
            trozo = trozo[: len(trozo) // 3 * 3]
            marcos[f"{hebra}{desfase + 1}"] = str(trozo.translate())
    return marcos


def main():
    p = argparse.ArgumentParser(description="Identificar una proteína a partir de ADN desconocido (blastx)")
    p.add_argument("--bd", default="swissprot", help="base de datos online del NCBI (swissprot o nr)")
    p.add_argument("--local", action="store_true",
                   help="usar la copia local de Swiss-Prot (antes: python preparar_bd.py swissprot)")
    p.add_argument("--repetir", action="store_true", help="volver a lanzar BLAST aunque haya resultados guardados")
    a = p.parse_args()
    hay_local = os.path.exists(BD_SWISSPROT + ".psq") or os.path.exists(BD_SWISSPROT + ".pal")

    adn = Seq(ADN_GEISER)
    print(f"ADN del géiser ({len(adn)} nt): {adn}\n")
    print("Las 6 traducciones posibles ('*' = codón de parada):")
    for marco, proteina in seis_marcos(adn).items():
        print(f"  {marco}: {proteina}{'   <- sin paradas' if '*' not in proteina else ''}")
    print("Varios marcos no tienen paradas, así que a simple vista no se sabe cuál es el bueno: lo decide BLAST.\n")

    ruta, donde = None, ""
    if not a.local:
        try:
            ruta = blast_online("blastx", a.bd, adn, f"ej2_blastx_{a.bd}.xml", repetir=a.repetir,
                                espera_max=10 * 60, hitlist_size=20)
            donde = f"{a.bd} (online)"
        except (ValueError, TiempoAgotado) as error:
            print(f"\nLa búsqueda online no ha terminado ({error}).")
            if not hay_local:
                raise SystemExit("Prepara Swiss-Prot en local con:  python preparar_bd.py swissprot\n"
                                 "y repite con:                    python ej2_enzimas.py --local")
            print("Se usa la copia local de Swiss-Prot.\n")
    if ruta is None:
        consulta = ruta_resultado("ej2_consulta.fasta")
        with open(consulta, "w") as f:
            f.write(f">ADN_geiser\n{adn}\n")
        ruta = blast_local("blastx", consulta, BD_SWISSPROT, "ej2_blastx_local.xml", repetir=a.repetir,
                           opciones=["-max_target_seqs", "20"])
        donde = "swissprot (local)"
    resultado = leer(ruta)
    print(f"\nblastx contra {donde}: {len(resultado)} proteínas encontradas\n")
    if len(resultado) == 0:
        print("No se ha encontrado ninguna proteína parecida.")
        return
    imprimir_hits(resultado, cuantos=10)

    mejor = resultado[0]
    hsp = mejor[0]
    m = medidas(resultado, mejor, hsp)
    print("\n" + "=" * 90)
    print(f"PROTEÍNA DESCUBIERTA: {mejor.description}")
    organismo = especie(mejor.description) or organismo_ncbi(mejor.accession)
    if organismo:
        print(f"Organismo: {organismo}")
    print("=" * 90)
    print(f"Código: {mejor.id} | identidad {m['identidad_%']:.1f} % en {hsp.aln_span} aminoácidos | "
          f"E-value {m['evalue']:.1e} | bit-score {m['bitscore']:.1f}")
    marco = hsp.query_frame
    print(f"Marco de lectura en el que está el gen: {'+' if marco > 0 else ''}{marco} "
          f"({'hebra directa' if marco > 0 else 'hebra complementaria'})")
    print(f"El fragmento cubre los aminoácidos {hsp.hit_start + 1}-{hsp.hit_end} de los {mejor.seq_len} "
          f"de la proteína ({m['cobertura_subject_%']:.1f} %).\n")
    imprimir_alineamiento(hsp)


if __name__ == "__main__":
    main()
