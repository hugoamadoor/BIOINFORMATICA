"""Verificación del Neighbor-Joining propio y comparación con UPGMA (código del grupo).

Uso:  python verificacion.py        (antes: python neighbor_joining.py)

1. Validación de la matriz: se comprueba que se rechazan matrices incorrectas.
2. Matrices pequeñas con solución conocida (4x4 y el ejemplo clásico de 5 taxones).
3. Árboles aleatorios: si las distancias son aditivas, NJ debe recuperar el árbol exacto.
4. Comparación con la implementación de referencia DistanceTreeConstructor.nj de Biopython
   (topología como conjunto de biparticiones, para no depender de cómo se escribe el Newick,
   y distancias entre hojas a lo largo del árbol).
5. Comparación UPGMA / NJ con las mismas distancias COX1.

Salidas: verificacion.txt, comparacion-ramas.csv y comparacion-upgma-nj.png.
"""
import csv
import io
import random
from pathlib import Path

import numpy as np
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from PIL import Image

from neighbor_joining import leer_y_validar_matriz, neighbor_joining, prueba_matriz_pequena

ROOT = Path(__file__).resolve().parent
TOL = 1e-5
informe = []


def escribir(texto=""):
    print(texto)
    informe.append(texto)


def leer_arbol(newick):
    return Phylo.read(io.StringIO(newick), "newick")


def biparticiones(arbol):
    """Topología sin raíz: conjunto de biparticiones no triviales {lado más pequeño (o el que tenga la 1.ª hoja)}."""
    hojas = sorted(t.name for t in arbol.get_terminals())
    total = frozenset(hojas)
    resultado = set()
    for clado in arbol.find_clades():
        lado = frozenset(t.name for t in clado.get_terminals())
        if 1 < len(lado) < len(hojas) - 1:
            resultado.add(lado if hojas[0] not in lado else total - lado)
    return resultado


def distancias_en_arbol(arbol, etiquetas):
    """Matriz de distancias entre hojas medidas sobre el árbol (distancias patrísticas)."""
    n = len(etiquetas)
    return np.array([[0.0 if i == j else arbol.distance(etiquetas[i], etiquetas[j]) for j in range(n)]
                     for i in range(n)])


def nj_biopython(etiquetas, matriz):
    triangular = [[float(matriz[i, j]) for j in range(i + 1)] for i in range(len(etiquetas))]
    return DistanceTreeConstructor().nj(DistanceMatrix(list(etiquetas), triangular))


def comparar_con_biopython(etiquetas, matriz):
    propio = leer_arbol(neighbor_joining(etiquetas, matriz))
    referencia = nj_biopython(etiquetas, matriz)
    misma_topologia = biparticiones(propio) == biparticiones(referencia)
    dif = np.max(np.abs(distancias_en_arbol(propio, etiquetas) - distancias_en_arbol(referencia, etiquetas)))
    return misma_topologia, dif


def arbol_aleatorio(n, rng):
    """Árbol binario aleatorio con ramas positivas; devuelve etiquetas y su matriz (aditiva)."""
    etiquetas = [f"T{i}" for i in range(n)]
    nodos = [f"{e}:{rng.uniform(0.05, 1.0):.6f}" for e in etiquetas]
    while len(nodos) > 2:
        a, b = rng.sample(range(len(nodos)), 2)
        nuevo = f"({nodos[a]},{nodos[b]}):{rng.uniform(0.05, 1.0):.6f}"
        nodos = [x for k, x in enumerate(nodos) if k not in (a, b)] + [nuevo]
    arbol = leer_arbol(f"({nodos[0]},{nodos[1]});")
    return etiquetas, distancias_en_arbol(arbol, etiquetas), arbol


def main():
    escribir("VERIFICACIÓN DEL NEIGHBOR-JOINING PROPIO")
    escribir("=" * 70)

    # 1. Validación de la matriz
    escribir("\n1. La validación rechaza matrices incorrectas")
    carpeta = ROOT / "pruebas"
    carpeta.mkdir(exist_ok=True)
    casos = {
        "no simétrica": [[0, 1, 2], [1, 0, 3], [2, 4, 0]],
        "diagonal no nula": [[0, 1, 2], [1, 0.5, 3], [2, 3, 0]],
        "distancia negativa": [[0, -1, 2], [-1, 0, 3], [2, 3, 0]],
    }
    for nombre, filas in casos.items():
        ruta = carpeta / f"matriz_{nombre.replace(' ', '_')}.csv"
        with ruta.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["especie", "A", "B", "C"])
            for e, fila in zip("ABC", filas):
                w.writerow([e] + fila)
        try:
            leer_y_validar_matriz(ruta)
            escribir(f"   {nombre:<20} NO se ha rechazado  <- ERROR")
        except ValueError as error:
            escribir(f"   {nombre:<20} rechazada: {error}")
    _, m_ok = leer_y_validar_matriz(ROOT / "distancias.csv")
    m_ruido = m_ok.copy()
    m_ruido[0, 1] += 1e-10  # asimetría por redondeo: debe aceptarse (tolerancia numérica)
    escribir("   asimetría de 1e-10 aceptada por la tolerancia: "
             f"{np.allclose(m_ruido, m_ruido.T, atol=1e-8)}")

    # 2. Matrices pequeñas con solución conocida
    escribir("\n2. Matrices pequeñas con solución conocida")
    escribir(f"   4x4: {prueba_matriz_pequena()}  (coincide con el árbol esperado)")
    et5 = list("abcde")
    m5 = np.array([[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]], float)
    arbol5 = leer_arbol(neighbor_joining(et5, m5))
    ramas = {t.name: round(t.branch_length, 6) for t in arbol5.get_terminals()}
    esperadas = {"a": 2.0, "b": 3.0, "c": 4.0, "d": 2.0, "e": 1.0}
    assert ramas == esperadas, ramas
    assert np.allclose(distancias_en_arbol(arbol5, et5), m5, atol=TOL)
    escribir(f"   5 taxones (ejemplo clásico de Saitou y Nei): ramas terminales {ramas}")
    escribir("   las distancias medidas sobre el árbol reproducen exactamente la matriz")

    # 3. Árboles aleatorios con distancias aditivas
    escribir("\n3. 200 árboles aleatorios (5-12 hojas) con distancias aditivas")
    rng = random.Random(19)
    recuperados = coinciden = 0
    for _ in range(200):
        etiquetas, matriz, original = arbol_aleatorio(rng.randint(5, 12), rng)
        propio = leer_arbol(neighbor_joining(etiquetas, matriz))
        if (biparticiones(propio) == biparticiones(original)
                and np.allclose(distancias_en_arbol(propio, etiquetas), matriz, atol=TOL)):
            recuperados += 1
        topo, dif = comparar_con_biopython(etiquetas, matriz)
        coinciden += topo and dif < TOL
    escribir(f"   árbol original recuperado exactamente: {recuperados}/200")
    escribir(f"   mismo resultado que Biopython (topología y distancias): {coinciden}/200")
    assert recuperados == 200 and coinciden == 200

    # 4. COX1 contra Biopython
    escribir("\n4. COX1: comparación con DistanceTreeConstructor.nj (Biopython)")
    etiquetas, matriz = leer_y_validar_matriz(ROOT / "distancias.csv")
    nj = leer_arbol(neighbor_joining(etiquetas, matriz))
    ref = nj_biopython(etiquetas, matriz)
    topo, dif = comparar_con_biopython(etiquetas, matriz)
    escribir(f"   misma topología sin raíz: {topo}")
    escribir(f"   diferencia máxima entre distancias sobre el árbol: {dif:.1e}")
    salida = io.StringIO()
    Phylo.write(ref, salida, "newick", format_branch_length="%.6f")
    escribir(f"   Newick de Biopython: {salida.getvalue().strip()}")
    escribir("   (Newick distinto al propio, pero describe el mismo árbol sin raíz)")
    assert topo and dif < TOL

    # 5. UPGMA frente a NJ
    escribir("\n5. UPGMA frente a NJ con las mismas distancias COX1")
    upgma = leer_arbol((ROOT / "arbol-upgma.nwk").read_text(encoding="utf-8"))
    nj_raiz = leer_arbol((ROOT / "arbol-nj-enraizado.nwk").read_text(encoding="utf-8"))

    def mostrar(bips):
        return ", ".join("{" + ", ".join(sorted(x.replace("_", " ") for x in b)) + "}" for b in sorted(bips, key=len))

    escribir(f"   biparticiones UPGMA: {mostrar(biparticiones(upgma))}")
    escribir(f"   biparticiones NJ:    {mostrar(biparticiones(nj))}")
    escribir(f"   misma topología sin raíz: {biparticiones(upgma) == biparticiones(nj)}")

    filas = []
    escribir(f"\n   {'Especie':<18}{'rama UPGMA':>12}{'rama NJ':>10}{'raíz→hoja UPGMA':>18}{'raíz→hoja NJ*':>15}")
    for e in etiquetas:
        ru, rn = upgma.find_any(e).branch_length, nj.find_any(e).branch_length
        du, dn = upgma.distance(e), nj_raiz.distance(e)
        filas.append([e.replace("_", " "), f"{ru:.6f}", f"{rn:.6f}", f"{du:.6f}", f"{dn:.6f}"])
        escribir(f"   {e.replace('_', ' '):<18}{ru:>12.6f}{rn:>10.6f}{du:>18.6f}{dn:>15.6f}")
    escribir("   * NJ enraizado a mitad de la rama del gibón (la posición de la raíz no la da NJ)")

    err_u = distancias_en_arbol(upgma, etiquetas) - matriz
    err_n = distancias_en_arbol(nj, etiquetas) - matriz
    iu, ju = np.unravel_index(np.argmax(np.abs(err_u)), err_u.shape)
    escribir("\n   ¿Reproduce el árbol las distancias de la matriz? (distancia sobre el árbol - distancia p)")
    escribir(f"   UPGMA: error máximo {np.max(np.abs(err_u)):.4f} ({etiquetas[iu]}–{etiquetas[ju]}), "
             f"suma de cuadrados {np.sum(np.triu(err_u, 1) ** 2):.6f}")
    escribir(f"   NJ:    error máximo {np.max(np.abs(err_n)):.4f}, "
             f"suma de cuadrados {np.sum(np.triu(err_n, 1) ** 2):.6f}")

    with (ROOT / "comparacion-ramas.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["especie", "rama_terminal_upgma", "rama_terminal_nj", "raiz_hoja_upgma", "raiz_hoja_nj_enraizado"])
        w.writerows(filas)

    # Figura comparativa (las dos imágenes generadas por neighbor_joining.py, una junto a otra)
    imagenes = [Image.open(ROOT / n).convert("RGB") for n in ("arbol-upgma.png", "arbol-nj.png")]
    alto = max(i.height for i in imagenes)
    lienzo = Image.new("RGB", (sum(i.width for i in imagenes), alto), "white")
    x = 0
    for i in imagenes:
        lienzo.paste(i, (x, 0))
        x += i.width
    lienzo.save(ROOT / "comparacion-upgma-nj.png")

    (ROOT / "verificacion.txt").write_text("\n".join(informe) + "\n", encoding="utf-8")
    print("\nResultados guardados en verificacion.txt, comparacion-ramas.csv y comparacion-upgma-nj.png")


if __name__ == "__main__":
    main()
