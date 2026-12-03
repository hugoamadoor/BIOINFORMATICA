"""Ejercicio 1: alerta epidemiológica. ¿Qué bacteria hay en el líquido cefalorraquídeo?

Uso:
    python ej1_meningitis.py              # online y local
    python ej1_meningitis.py --online     # solo online
    python ej1_meningitis.py --local      # solo local (necesita: python preparar_bd.py 16s)

Del líquido cefalorraquídeo del paciente se ha amplificado por PCR un trozo del gen del ARN
ribosomal 16S. Este gen lo tienen todas las bacterias y tiene zonas que cambian de una especie
a otra, así que sirve de "código de barras" para identificarlas.

Búsqueda: blastn (nucleótidos contra nucleótidos) en la base de datos 16S_ribosomal_RNA del
NCBI (16S de cepas tipo de bacterias y arqueas, revisadas), de dos formas:
  - online: NCBIWWW.qblast, en los servidores del NCBI;
  - local:  el programa blastn de BLAST+ en nuestro ordenador, con la base de datos descargada.
"""
import argparse
import os

from Bio.Seq import Seq

from comun import TiempoAgotado, blast_local, blast_online, especie, hay_resultado, imprimir_alineamiento, imprimir_hits, leer, medidas, ruta_resultado
from preparar_bd import BD_16S

# Secuencia del enunciado. Empieza con un espacio, que se quita con strip().
SECUENCIA_LCR = " GACGGCAGCACAGAGAAGCTTGCTTCTCGGGTGGCGAGTGGCGAACGGGTGAGTAA".strip()

# Búsquedas online que se prueban en orden: (base de datos, filtro de Entrez, espera máxima en s).
# 1) La base de datos 16S del NCBI (la misma que se descarga en local). En nuestras pruebas el
#    NCBI acepta la petición pero la deja en cola sin terminar: esa base de datos solo funciona
#    bien desde la web, no desde la API que usa qblast. Por eso se espera poco.
# 2) nt (todas las secuencias de nucleótidos) filtrada para quedarse con el 16S de bacterias.
BD_ONLINE = [
    ("rRNA_typestrains/16S_ribosomal_RNA", "(none)", 3 * 60),
    ("nt", '"16S ribosomal RNA"[Title] AND Bacteria[Organism]', 15 * 60),
]

# Principales bacterias que causan meningitis bacteriana
CAUSAN_MENINGITIS = {
    "Neisseria meningitidis": "meningococo: meningitis y sepsis meningocócica (las petequias son típicas)",
    "Streptococcus pneumoniae": "neumococo: la causa más frecuente de meningitis bacteriana",
    "Haemophilus influenzae": "causa clásica de meningitis infantil (menos frecuente desde la vacuna Hib)",
    "Streptococcus agalactiae": "estreptococo del grupo B: meningitis en recién nacidos",
    "Listeria monocytogenes": "meningitis en recién nacidos, ancianos e inmunodeprimidos",
    "Escherichia coli": "meningitis en recién nacidos",
}


def nombre_especie(hit):
    """En la base de datos 16S la descripción es del tipo 'Neisseria meningitidis strain X 16S ribosomal RNA...'."""
    return especie(hit.description) or " ".join(hit.description.split()[:2])


def analizar(ruta, etiqueta):
    resultado = leer(ruta)
    print(f"\n--- Resultado {etiqueta}: {len(resultado)} secuencias encontradas (consulta de {resultado.seq_len} nt) ---\n")
    if len(resultado) == 0:
        print("No se ha encontrado ninguna secuencia parecida.")
        return None
    imprimir_hits(resultado, cuantos=10)

    mejor = resultado[0]
    m = medidas(resultado, mejor, mejor[0])
    print(f"\nMejor resultado: {mejor.description}")
    print(f"  identidad {m['identidad_%']:.1f} % | cobertura de la consulta {m['cobertura_query_%']:.1f} % | "
          f"E-value {m['evalue']:.1e} | bit-score {m['bitscore']:.1f}")
    imprimir_alineamiento(mejor[0])

    # ¿Hay otras especies con la misma puntuación? Con un fragmento tan corto puede pasar.
    empatadas = sorted({" ".join(nombre_especie(h).split()[:2]) for h in resultado
                        if abs(h[0].bitscore - mejor[0].bitscore) < 1e-6})
    print(f"Especies con la misma puntuación máxima ({len(empatadas)}): {', '.join(empatadas)}")
    return empatadas


def diagnostico(empatadas):
    print("\n" + "=" * 90)
    print("DIAGNÓSTICO")
    print("=" * 90)
    peligrosas = [e for e in empatadas if e in CAUSAN_MENINGITIS]
    for e in peligrosas:
        print(f"  ! {e}: {CAUSAN_MENINGITIS[e]}")
    if peligrosas:
        print("\n  -> SÍ es una emergencia vital: la secuencia corresponde a una bacteria que causa meningitis.")
        if len(empatadas) > 1:
            print(f"     Ojo: el fragmento es muy corto ({len(SECUENCIA_LCR)} nt) y empata con otras especies,")
            print("     así que no permite separar la especie con total seguridad. Con los síntomas (fiebre,")
            print("     rigidez de nuca y petequias) lo más probable es el meningococo, pero habría que")
            print("     confirmarlo con una región más larga del 16S, un cultivo o una PCR específica.")
    else:
        print("  -> La mejor coincidencia no es ninguna de las bacterias típicas de meningitis.")
        print("     Revisa la lista de resultados antes de descartar la emergencia.")


def main():
    p = argparse.ArgumentParser(description="Identificación de la bacteria del LCR con BLAST (16S)")
    p.add_argument("--online", action="store_true", help="solo la búsqueda online")
    p.add_argument("--local", action="store_true", help="solo la búsqueda local")
    p.add_argument("--repetir", action="store_true", help="volver a lanzar BLAST aunque haya resultados guardados")
    a = p.parse_args()
    hacer_online = a.online or not a.local
    hacer_local = a.local or not a.online

    antiguo = ruta_resultado("ej1_online.xml")  # versión anterior del script: ese resultado salió de nt
    if hay_resultado(antiguo) and not os.path.exists(ruta_resultado("ej1_online_2.xml")):
        os.replace(antiguo, ruta_resultado("ej1_online_2.xml"))

    print(f"Secuencia del paciente ({len(SECUENCIA_LCR)} nt): {SECUENCIA_LCR}")
    especies = {}

    if hacer_online:
        print("\n" + "=" * 90 + "\nBLAST ONLINE (servidores del NCBI)\n" + "=" * 90)
        # Cada base de datos guarda su propio XML. Si ya hay uno guardado, se usa sin preguntar al NCBI.
        opciones = [(bd, filtro, espera, f"ej1_online_{i + 1}.xml") for i, (bd, filtro, espera) in enumerate(BD_ONLINE)]
        guardadas = [o for o in opciones if hay_resultado(ruta_resultado(o[3]))]
        if guardadas and not a.repetir:
            opciones = guardadas[:1]
        for base_datos, filtro, espera, nombre_xml in opciones:
            try:
                ruta = blast_online("blastn", base_datos, Seq(SECUENCIA_LCR), nombre_xml, repetir=a.repetir,
                                    espera_max=espera, hitlist_size=50, entrez_query=filtro)
                texto_bd = base_datos if filtro == "(none)" else f"{base_datos}, filtrada con {filtro}"
                especies["online"] = analizar(ruta, f"online ({texto_bd})")
                break
            except (ValueError, TiempoAgotado) as error:
                print(f"  No ha funcionado con '{base_datos}': {error}. Se prueba la siguiente opción.\n")
        else:
            print("Ninguna búsqueda online ha terminado. El NCBI puede estar saturado: prueba más tarde con\n"
                  "  python ej1_meningitis.py --online")

    if hacer_local:
        print("\n" + "=" * 90 + "\nBLAST LOCAL (BLAST+ en este ordenador)\n" + "=" * 90)
        consulta = ruta_resultado("ej1_consulta.fasta")
        with open(consulta, "w") as f:
            f.write(f">LCR_paciente\n{SECUENCIA_LCR}\n")
        ruta = blast_local("blastn", consulta, BD_16S, "ej1_local.xml", repetir=a.repetir,
                           opciones=["-max_target_seqs", "50"])
        especies["local"] = analizar(ruta, "local")

    if especies.get("online") is not None and especies.get("local") is not None:
        iguales = especies["online"] == especies["local"]
        print(f"\n¿Online y local dan las mismas especies en cabeza? {'Sí' if iguales else 'No'}")
        if not iguales:
            print("  Es normal: no se busca en la misma base de datos. En local está solo el 16S de cepas de")
            print("  referencia revisadas; online se ha buscado en nt, que incluye también secuencias de bacterias")
            print("  no cultivadas y de muchas más cepas, así que hay más secuencias idénticas que empatan.")

    resultado_final = especies.get("local") or especies.get("online")
    if resultado_final:
        diagnostico(resultado_final)


if __name__ == "__main__":
    main()
