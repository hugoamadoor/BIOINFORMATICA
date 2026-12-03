"""Neighbor-Joining propio (código del grupo, no proporcionado por el profesor).

Uso:  python neighbor_joining.py

Entrada: distancias.csv (matriz de distancias p generada por procesar_datos.py).
Salidas: arbol-nj.nwk (árbol sin raíz), arbol-nj-enraizado.nwk (enraizado con el gibón como grupo
externo, solo para dibujarlo), arbol-nj.png, arbol-upgma.png e iteraciones-nj.txt.

El algoritmo (matriz Q, longitudes de rama y actualización de distancias) está programado a mano.
Solo se usan bibliotecas para leer el CSV (csv), las matrices (numpy), el dibujo (matplotlib) y para
enraizar el árbol ya construido con el grupo externo (Bio.Phylo).
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent

def leer_y_validar_matriz(ruta_csv, tol=1e-8):
    with open(ruta_csv, mode="r", encoding="utf-8") as f:
        lector = list(csv.reader(f))
    etiquetas = [e.strip().replace(" ", "_") for e in lector[0][1:] if e.strip()]
    filas_nombres, datos = [], []
    for fila in lector[1:]:
        if not fila or not fila[0].strip():
            continue
        filas_nombres.append(fila[0].strip().replace(" ", "_"))
        datos.append([float(x) for x in fila[1 : len(etiquetas) + 1]])
    matriz = np.array(datos, dtype=float)
    if matriz.ndim != 2 or matriz.shape[0] != matriz.shape[1]:
        raise ValueError("La matriz no es cuadrada.")
    if etiquetas != filas_nombres:
        raise ValueError("Las etiquetas de filas y columnas no coinciden.")
    if not np.allclose(matriz, matriz.T, atol=tol):
        raise ValueError("La matriz no es simétrica.")
    if not np.allclose(np.diag(matriz), 0.0, atol=tol):
        raise ValueError("La diagonal principal no es nula.")
    if np.any(matriz < -tol):
        raise ValueError("La matriz contiene distancias negativas.")
    return etiquetas, np.maximum(matriz, 0.0)

def neighbor_joining(etiquetas, matriz_dist, ruta_registro=None):
    nodos = list(etiquetas)
    D = matriz_dist.copy().astype(float)
    historial = []
    paso = 1
    while len(nodos) > 3:
        n = len(nodos)
        r = np.sum(D, axis=1)
        Q = np.zeros((n, n), dtype=float)
        for i in range(n):
            for j in range(n):
                if i != j:
                    Q[i, j] = (n - 2) * D[i, j] - r[i] - r[j]
        min_q, par_i, par_j = np.inf, -1, -1
        for i in range(n):
            for j in range(i + 1, n):
                if Q[i, j] < min_q:
                    min_q, par_i, par_j = Q[i, j], i, j
        nodo_a, nodo_b, d_ab = nodos[par_i], nodos[par_j], D[par_i, par_j]
        rama_a = 0.5 * d_ab + (r[par_i] - r[par_j]) / (2.0 * (n - 2))
        rama_b = d_ab - rama_a
        nuevo_nodo = f"({nodo_a}:{rama_a:.6f},{nodo_b}:{rama_b:.6f})"
        restantes = [k for k in range(n) if k not in (par_i, par_j)]
        dist_u = [max(0.0, 0.5 * (D[par_i, k] + D[par_j, k] - d_ab)) for k in restantes]
        nuevos_nodos = [nuevo_nodo] + [nodos[k] for k in restantes]
        m = len(nuevos_nodos)
        nueva_D = np.zeros((m, m), dtype=float)
        for idx, d_val in enumerate(dist_u):
            nueva_D[0, idx + 1] = nueva_D[idx + 1, 0] = d_val
        for idx1, k1 in enumerate(restantes):
            for idx2, k2 in enumerate(restantes):
                nueva_D[idx1 + 1, idx2 + 1] = D[k1, k2]
        historial.append(
            f"=== ITERACIÓN {paso} (n = {n}) ===\n"
            f"Nodos activos: {nodos}\nMatriz Q:\n{np.round(Q, 6)}\n"
            f"Par seleccionado: ({nodo_a}, {nodo_b}) | Q_min = {min_q:.6f}\n"
            f"Ramas: {nodo_a} = {rama_a:.6f}, {nodo_b} = {rama_b:.6f}\n"
            f"Matriz actualizada:\n{np.round(nueva_D, 6)}\n"
        )
        nodos, D = nuevos_nodos, nueva_D
        paso += 1
    d01, d02, d12 = D[0, 1], D[0, 2], D[1, 2]
    rama_0 = 0.5 * (d01 + d02 - d12)
    rama_1 = 0.5 * (d01 + d12 - d02)
    rama_2 = 0.5 * (d02 + d12 - d01)
    historial.append(f"=== UNIÓN FINAL (n = 3) ===\nNodos: {nodos}\nRamas: {rama_0:.6f}, {rama_1:.6f}, {rama_2:.6f}\n")
    newick = f"({nodos[0]}:{rama_0:.6f},{nodos[1]}:{rama_1:.6f},{nodos[2]}:{rama_2:.6f});"
    if ruta_registro:
        Path(ruta_registro).write_text("\n".join(historial), encoding="utf-8")
    return newick

def parse_newick(nwk):
    s = nwk.strip().rstrip(";").strip()
    idx = 0
    def parse_node():
        nonlocal idx
        children = []
        if idx < len(s) and s[idx] == "(":
            idx += 1
            while True:
                children.append(parse_node())
                if idx < len(s) and s[idx] == ",":
                    idx += 1
                elif idx < len(s) and s[idx] == ")":
                    idx += 1
                    break
        name_chars = []
        while idx < len(s) and s[idx] not in ":,)":
            name_chars.append(s[idx])
            idx += 1
        name = "".join(name_chars).strip()
        length = 0.0
        if idx < len(s) and s[idx] == ":":
            idx += 1
            len_chars = []
            while idx < len(s) and s[idx] not in ",)":
                len_chars.append(s[idx])
                idx += 1
            length = float("".join(len_chars).strip())
        return {"name": name, "length": length, "children": children}
    return parse_node()

def representar_arbol(newick_str, ruta_png, titulo):
    raiz = parse_newick(newick_str)
    contador = [0]
    max_x = [0.0]
    def layout(nodo, x=0.0):
        nodo["x"] = x
        if x > max_x[0]:
            max_x[0] = x
        if not nodo["children"]:
            nodo["y"] = float(contador[0])
            contador[0] += 1
        else:
            ys = []
            for h in nodo["children"]:
                layout(h, x + h["length"])
                ys.append(h["y"])
            nodo["y"] = sum(ys) / len(ys)
    layout(raiz)
    fig, ax = plt.subplots(figsize=(9, 4.8), facecolor="#f9fbfd")
    ax.set_facecolor("#f9fbfd")
    def dibujar(nodo):
        if nodo["children"]:
            ys = [h["y"] for h in nodo["children"]]
            ax.plot([nodo["x"], nodo["x"]], [min(ys), max(ys)], color="#18324b", linewidth=2)
            for h in nodo["children"]:
                ax.plot([nodo["x"], h["x"]], [h["y"], h["y"]], color="#18324b", linewidth=2)
                dibujar(h)
        else:
            etiqueta = nodo["name"].replace("_", " ")
            ax.text(nodo["x"] + max_x[0] * 0.015, nodo["y"], etiqueta, va="center", ha="left", fontsize=11, fontstyle="italic", color="#18324b")
    dibujar(raiz)
    ax.set_xlim(-max_x[0] * 0.04, max_x[0] * 1.35)
    ax.set_ylim(-0.6, contador[0] - 0.4)
    ax.invert_yaxis()
    ax.set_yticks([])
    for borde in ("top", "right", "left"):
        ax.spines[borde].set_visible(False)
    ax.set_title(titulo, fontsize=13, fontweight="bold", color="#18324b", pad=12)
    ax.set_xlabel("Distancia genética (unidades de distancia p)", fontsize=10, color="#18324b")
    plt.tight_layout()
    plt.savefig(ruta_png, dpi=200)
    plt.close(fig)

GRUPO_EXTERNO = "Hylobates_lar"  # el gibón es el más alejado de los grandes simios (Hominidae)


def enraizar(newick, grupo_externo=GRUPO_EXTERNO):
    """NJ da un árbol sin raíz. Para dibujarlo se enraiza con un grupo externo (Bio.Phylo).

    Enraizar no cambia la topología ni las longitudes: solo decide desde dónde se dibuja.
    """
    import io
    from Bio import Phylo
    arbol = Phylo.read(io.StringIO(newick), "newick")
    # La raíz se pone a mitad de la rama del grupo externo: NJ no dice en qué punto de esa rama está
    mitad = arbol.find_any(grupo_externo).branch_length / 2
    arbol.root_with_outgroup(grupo_externo, outgroup_branch_length=mitad)
    salida = io.StringIO()
    Phylo.write(arbol, salida, "newick", format_branch_length="%.6f")
    return salida.getvalue().strip()


def prueba_matriz_pequena():
    """Matriz aditiva 4x4 cuyo árbol se conoce: A:1.5, B:0.5, rama interna 5.5, C:1, D:2."""
    et_p = ["A", "B", "C", "D"]
    mat_p = np.array([[0.,2.,8.,9.],[2.,0.,7.,8.],[8.,7.,0.,3.],[9.,8.,3.,0.]])
    nwk = neighbor_joining(et_p, mat_p)
    esperado = "((A:1.500000,B:0.500000):5.500000,C:1.000000,D:2.000000);"
    assert nwk == esperado, f"Prueba 4x4 fallida: {nwk}"
    return nwk


if __name__ == "__main__":
    print("Prueba matriz 4x4 (resultado esperado comprobado):", prueba_matriz_pequena())

    et, mat = leer_y_validar_matriz(ROOT / "distancias.csv")
    nwk_nj = neighbor_joining(et, mat, ruta_registro=ROOT / "iteraciones-nj.txt")
    (ROOT / "arbol-nj.nwk").write_text(nwk_nj + "\n", encoding="utf-8")
    nwk_raiz = enraizar(nwk_nj)
    (ROOT / "arbol-nj-enraizado.nwk").write_text(nwk_raiz + "\n", encoding="utf-8")
    representar_arbol(nwk_raiz, ROOT / "arbol-nj.png",
                      "Árbol Neighbor-Joining (COX1), enraizado con Hylobates lar como grupo externo")
    print("Newick NJ (COX1, sin raíz):", nwk_nj)
    print("Newick NJ enraizado      :", nwk_raiz)

    ruta_upgma = ROOT / "arbol-upgma.nwk"
    if ruta_upgma.exists():
        nwk_upgma = ruta_upgma.read_text(encoding="utf-8").strip()
        representar_arbol(nwk_upgma, ROOT / "arbol-upgma.png", "Árbol filogenético UPGMA (COX1)")
        print("Imagen UPGMA generada: arbol-upgma.png")
