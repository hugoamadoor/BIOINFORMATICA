# Práctica A: reconstrucción filogenética (UPGMA y Neighbor-Joining)

Universidad de Las Palmas de Gran Canaria · Grado en Ciencia e Ingeniería de Datos  
Bioinformática · Curso 2026/2027 · Práctica · Filogenética computacional  
**Grupo 19:** Hugo Amador Hidalgo y Sara Lillo  
Repositorio: https://github.com/hugoamadoor/BIOINFORMATICA/tree/main/practica-A-filogenia

Gen mitocondrial COX1 de cinco primates (humano, chimpancé, gorila, orangután y gibón). A partir de
los scripts proporcionados (extracción de COX1, alineamiento, distancias p, UPGMA y animación) se
implementa **Neighbor-Joining (NJ) propio**, se verifica y se compara con UPGMA. El informe está en
`informe-practica-A.pdf`.

## Código proporcionado y código propio

| Fichero | Autoría | Qué hace |
|---|---|---|
| `procesar_datos.py` | proporcionado | Extrae y valida COX1 de los GenBank, alinea, calcula distancias p, construye UPGMA y exporta los resultados. |
| `generar_animacion.py` | proporcionado | Genera `imagenes/construccion-upgma.gif` y `imagenes/arbol-upgma.png` a partir de `resultados.json` y `arbol-upgma.nwk`. |
| `neighbor_joining.py` | **propio** | Lee y valida `distancias.csv`, construye el árbol NJ (matriz Q, ramas, actualización de distancias), exporta Newick, registra las iteraciones y dibuja los árboles. |
| `verificacion.py` | **propio** | Pruebas con matrices de solución conocida y árboles aleatorios, comparación con `DistanceTreeConstructor.nj` de Biopython y comparación UPGMA / NJ. |
| `descargar_genbank.py` | **propio** | Descarga los cinco registros GenBank en `genbank/` con los nombres que espera `procesar_datos.py`. |
| `tests/test_nj.py` | **propio** | Pruebas automáticas (pytest). |

El algoritmo NJ está programado a mano: no se llama a ninguna función de biblioteca que haga NJ.
Biopython solo se usa en `neighbor_joining.py` para enraizar el árbol ya construido (para dibujarlo) y,
en `verificacion.py`, como implementación de referencia con la que comparar.

## Ejecución

```bash
pip install -r requirements.txt
export NCBI_EMAIL=tu_correo@ulpgc.es
python descargar_genbank.py      # 1. registros GenBank -> genbank/
python procesar_datos.py         # 2. COX1, alineamiento, distancias p y UPGMA
python generar_animacion.py      # 3. animación de UPGMA -> imagenes/
python neighbor_joining.py       # 4. árbol NJ propio
python verificacion.py           # 5. pruebas y comparación UPGMA / NJ
python -m pytest -q tests
```

Para NJ basta con `distancias.csv`, que ya está incluido: los pasos 1-3 solo hacen falta para
regenerar los datos y la animación.

## Bibliotecas

Biopython (`SeqIO`, `Align`, `Phylo`, `Entrez` y, solo como referencia, `TreeConstruction`), NumPy,
Matplotlib, Pillow y pytest; de la biblioteca estándar, `csv`, `json`, `pathlib`, `io` y `random`.

## Ficheros de resultados

| Fichero | Contenido |
|---|---|
| `validacion-cox1.csv` | Comprobaciones de cada gen COX1 extraído |
| `secuencias-cox1.fasta`, `alineamiento-cox1.fasta` | Secuencias y alineamiento (1560 columnas) |
| `diferencias.csv`, `distancias.csv` | Diferencias y distancias p por pares |
| `iteraciones-upgma.csv`, `arbol-upgma.nwk`, `arbol-upgma.png` | UPGMA |
| `iteraciones-nj.txt`, `arbol-nj.nwk`, `arbol-nj-enraizado.nwk`, `arbol-nj.png` | NJ propio |
| `verificacion.txt`, `comparacion-ramas.csv`, `comparacion-upgma-nj.png` | Verificación y comparación |
| `resultados.json`, `imagenes/` | Resultados para la animación y animación de UPGMA |

## Resultado principal

UPGMA y NJ recuperan la **misma topología sin raíz**: {humano, chimpancé} | {gorila} | {orangután,
gibón}. Enraizando NJ con el gibón como grupo externo, los dos árboles coinciden también como árboles
con raíz: ((((humano, chimpancé), gorila), orangután), gibón). Cambian las longitudes de las ramas:
UPGMA pone todas las especies a la misma distancia de la raíz (reloj molecular) y NJ no.
