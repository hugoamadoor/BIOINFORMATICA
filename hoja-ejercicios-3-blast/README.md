# Hoja de Ejercicios 3: BLAST online y local

Universidad de Las Palmas de Gran Canaria · Grado en Ciencia e Ingeniería de Datos  
Bioinformática (prácticas de laboratorio) · Curso 2026/2027 · Sesión T04  
**Grupo 19:** Hugo Amador Hidalgo y Sara Lillo  
Repositorio: https://github.com/hugoamadoor/BIOINFORMATICA/tree/main/hoja-ejercicios-3-blast

Cuatro búsquedas con BLAST desde Python (Biopython), unas en los servidores del NCBI
(`NCBIWWW.qblast`) y otras en el propio ordenador (BLAST+ llamado con `subprocess`).
Los resultados se guardan en XML (`-outfmt 5`) y se leen con `Bio.SearchIO`.

| Script | Ejercicio | Programa y base de datos | Dónde |
|---|---|---|---|
| `ej1_meningitis.py` | 1. Alerta epidemiológica | `blastn` contra 16S_ribosomal_RNA | online (web del NCBI) y local |
| `ej2_enzimas.py` | 2. Caza de enzimas | `blastx` contra Swiss-Prot | online (o local) |
| `ej3_genoma_humano.py` | 3. Proteínas célebres | `tblastn` contra el genoma humano GRCh38 | local |
| `ej4_arbol_vida.py` | 4. El árbol de la vida | `blastp` contra nr (o Swiss-Prot en local) | online (web del NCBI) |

## Instalación

1. Dependencias de Python:

   ```bash
   pip install -r requirements.txt
   ```

2. **BLAST+** (para las búsquedas locales de los cuatro ejercicios). En un Mac, cualquiera de estas dos opciones:
   - Instalador del NCBI: descargar `ncbi-blast-2.17.0+-universal.dmg` de
     https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ y abrirlo.
   - Con conda: `conda install -c bioconda -c conda-forge blast`

   Comprobar que funciona con `blastn -version`. Si los programas están en una carpeta que no
   está en el PATH, se puede indicar con `export BLAST_BIN=/ruta/a/ncbi-blast/bin`.

3. Correo para el NCBI (lo pide para usar sus servidores):

   ```bash
   export NCBI_EMAIL=tu_correo@ulpgc.es
   ```

4. Bases de datos locales (se guardan en `bases_datos/`, que no se sube a GitHub):

   ```bash
   python preparar_bd.py 16s       # 16S del NCBI, unos 70 MB, 1 minuto
   python preparar_bd.py swissprot # Swiss-Prot del NCBI (~225 MB), para los ejercicios 2 y 4 en local
   python preparar_bd.py genoma    # genoma humano, ~900 MB de descarga y 10-20 min de makeblastdb
   ```

## Uso

```bash
python ej1_meningitis.py          # o: --online / --local
python ej2_enzimas.py             # o: --bd nr / --local
python ej3_genoma_humano.py
python ej4_arbol_vida.py          # o: --local
python -m pytest -q tests
```

Cada búsqueda guarda su XML en `resultados/`. Si el XML ya existe, el script lo reutiliza y no
vuelve a lanzar BLAST (el servicio del NCBI es gratuito y limita las peticiones). Para repetir
una búsqueda se añade `--repetir`.

## Decisiones tomadas

- **Ejercicio 1.** El 16S es un gen que tienen todas las bacterias, con zonas que cambian entre
  especies: sirve de "código de barras". Se usa `blastn` (ADN contra ADN) contra la base de datos
  16S_ribosomal_RNA del NCBI (16S de cepas tipo, revisadas), online y descargada en local. La
  secuencia del enunciado empieza con un espacio, que se quita antes de buscar. Como el fragmento
  es corto (56 nt), el script comprueba qué especies empatan con la mejor puntuación.
- **BLAST online y la cola del NCBI.** `qblast` no tiene tiempo límite: si el NCBI deja una
  búsqueda en cola, se queda esperando para siempre. Por eso el script lanza `qblast` con un límite
  (3-30 minutos según la búsqueda) y, si no llega a tiempo, usa una alternativa. Durante nuestras
  pruebas, las búsquedas contra 16S, Swiss-Prot y nr se quedaron en cola sin terminar, mientras que
  la búsqueda contra nt terminó en 82 s.
- **16S online.** Se intenta primero `rRNA_typestrains/16S_ribosomal_RNA`; si no termina, se busca en
  `nt` filtrando con `"16S ribosomal RNA"[Title] AND Bacteria[Organism]`, que equivale a buscar entre
  las secuencias 16S de bacterias.
- **Rutas con espacios.** BLAST interpreta los espacios del parámetro `-db` como varias bases de
  datos, así que `blastn` y `makeblastdb` se ejecutan desde la carpeta de la base de datos.
- **Ejercicio 2.** No se sabe la hebra ni el marco de lectura, así que hay 6 traducciones
  posibles. `blastx` traduce el ADN en los 6 marcos y busca cada traducción en una base de datos
  de proteínas. Se busca a nivel de proteína porque cambia más despacio que el ADN. Se usa
  Swiss-Prot porque sus proteínas tienen nombre y función revisados. Si la búsqueda online no
  termina en 10 minutos, se usa la copia local de Swiss-Prot (`blastx` local, como en el ejemplo
  de clase).
- **Ejercicio 3.** Proteínas: hemoglobina beta (P68871), mioglobina (P02144) y colágeno I alfa-1
  (P02452), las mismas de la Hoja 1. Las consultas son proteínas y la base de datos es ADN, así que
  se usa `tblastn`, que traduce el genoma. **Las tres proteínas van en un único FASTA y BLAST se
  lanza una sola vez**; el XML trae un resultado por proteína. Genoma: ensamblaje primario de
  GRCh38 de Ensembl, sin las versiones alternativas de algunas regiones (que harían salir cada
  gen repetido).
- **Exones en el ejercicio 3.** Los genes humanos tienen intrones, así que cada exón aparece como
  un HSP distinto. El script reconstruye el gen juntando los HSPs con ≥ 80 % de identidad, cercanos
  (200 kb), en la misma hebra y que no repitan la misma parte de la proteína. Así se descartan
  genes parientes que están al lado (por ejemplo HBD junto a HBB).
- **Ejercicio 4.** Se piden 250 resultados en una sola búsqueda: se imprimen los 10 mejores, como
  pide el enunciado, y además el mejor de cada especie distinta, para ver la evolución en los
  vertebrados aunque los 10 primeros sean copias casi idénticas de primates. Si nr no responde en
  30 minutos, se puede lanzar la búsqueda en la web del NCBI y guardar su XML como
  `resultados/ej4_blastp_nr.xml` (el script lo lee), o usar `--local` (Swiss-Prot en local).
- **Medidas** (como en la sesión 4): identidad = coincidencias / longitud del HSP; cobertura de la
  consulta = parte de la consulta alineada; cobertura del sujeto = parte de la secuencia de la base
  de datos alineada; E-value (alineamientos que se esperarían por azar) y bit-score (puntuación
  normalizada, comparable entre bases de datos).

## Resultados y comentarios

### Ejercicio 1: alerta epidemiológica

| Búsqueda | Mejor resultado | Identidad | E-value | Siguientes |
|---|---|---|---|---|
| Local (16S_ribosomal_RNA descargada) | *Neisseria meningitidis* M1027 | 100 % (56/56) | 4.7·10⁻²³ | otras *Neisseria*, 98.2 % |
| Online (16S_ribosomal_RNA, web del NCBI) | *Neisseria meningitidis* M1027 | 100 % (56/56) | 4.7·10⁻²³ | otras *Neisseria*, 98.2 % |

**Sí es una emergencia vital: la secuencia es del meningococo** (*Neisseria meningitidis*), causa de
meningitis y sepsis meningocócica, que encaja con la fiebre, la rigidez de nuca y las petequias.

- **Online y local dan exactamente el mismo resultado**, con la misma puntuación (bit-score 104.5)
  y el mismo E-value, porque se busca en la misma base de datos (16S de cepas de referencia).
- Solo el meningococo coincide al 100 %. Las demás *Neisseria* (*gonorrhoeae*, *sicca*, *cinerea*,
  *mucosa*…) tienen una base distinta de 56 (98.2 %): con esta base de datos curada esa única
  diferencia basta para separarlas. Aun así, con un fragmento tan corto convendría confirmarlo con
  una región más larga del 16S, un cultivo o una PCR específica.
- La búsqueda online con `qblast` contra 16S se quedó en cola sin terminar, así que se lanzó con los
  mismos parámetros en la web del NCBI (RID H3A0FYHH014) y su XML se guardó en
  `resultados/ej1_online_1.xml`. El plan B del script (buscar en nt filtrando el 16S de bacterias,
  `resultados/ej1_online_2.xml`) también da el meningococo al 100 %, pero empatado con clones de
  bacterias no cultivadas y *N. zoodegmatis*, porque nt contiene muchas más secuencias.

### Ejercicio 2: caza de enzimas

**Proteína descubierta: ADN polimerasa I termoestable de *Thermus aquaticus* (Taq polimerasa,
P19821)**, la enzima de la PCR, que resiste el calor porque viene de una bacteria de las fuentes
termales de Yellowstone.

- 100 % de identidad en 23 aminoácidos (aminoácidos 241-263 de 832), E-value 2.6·10⁻⁸.
- El gen estaba en el **marco +1** (hebra directa). Ninguno de los 6 marcos tenía codones de parada,
  así que solo BLAST podía decidir cuál era el bueno.
- Los resultados 2-5 son polimerasas termoestables de otras bacterias (68-73 % de identidad); a partir
  del 6.º el E-value es mayor que 1: son coincidencias por azar.
- Se hizo con `blastx` local contra Swiss-Prot porque la búsqueda online se quedó en cola.

### Ejercicio 3: proteínas célebres contra el genoma humano

Una sola ejecución de `tblastn` (12 s) con las tres proteínas:

| Proteína | Cromosoma (esperado) | Región encontrada | Exones | Cobertura |
|---|---|---|---|---|
| Hemoglobina beta (HBB) | 11 (11p15.4) | 11:5.225.601-5.227.021, hebra − | 3 | 100 % |
| Mioglobina (MB) | 22 (22q12.3) | 22:35.607.300-35.617.257, hebra − | 3 | 100 % |
| Colágeno I alfa-1 (COL1A1) | 17 (17q21.33) | 17:50.199.754-50.199.948, hebra − | 1 (45 en detalle) | 4 % (93 % en detalle) |

- Los tres genes están en el cromosoma esperado y en la hebra complementaria.
- **Hemoglobina beta:** sus 3 exones. En el cromosoma 11 aparecen 14 HSPs más: son los genes
  vecinos de la misma familia (*HBD*, *HBG1*, *HBG2*, *HBE1*). En el cromosoma 16 (0.18 Mb), con un
  31 % de identidad, está la familia de la hemoglobina alfa.
- **Mioglobina:** sus 3 exones, repartidos en 10 kb porque los intrones son largos. No encuentra las
  hemoglobinas: con un 25 % de parecido son demasiado lejanas para buscarlas en todo el genoma.
- **Colágeno:** en la búsqueda global solo sale 1 exón. Sus exones son muy cortos (casi todos de 54
  bases, 18 aminoácidos) y repetitivos (Gly-X-Y), así que BLAST los tapa con el filtro de baja
  complejidad (SEG) y, en un espacio de búsqueda de 3.100 millones de bases, no llegan a un E-value
  significativo. En cambio, la lista de cromosomas es un mapa de la familia del colágeno: 12
  (*COL2A1*, 47.97 Mb), 7 (*COL1A2*, 94.43 Mb), 2 (*COL3A1*, 189.01 Mb), 19 (*COL5A3*, 9.96 Mb),
  1 (*COL11A1*, 102.88 Mb) y 6 (*COL11A2*, 33.16 Mb).
- **Aportación, búsqueda en detalle (`--detalle`):** una vez localizado el gen, se extrae su región
  (± 60 kb) con `blastdbcmd` y se vuelve a buscar la proteína solo ahí, sin filtro SEG y sin huecos,
  para que ningún alineamiento cruce un intrón. Resultado: **45 de los 51 exones de COL1A1, que
  cubren el 93 % de la proteína**, en el orden correcto. Se descartan los HSPs que rompen el orden del
  gen (coincidencias con otra repetición Gly-X-Y del mismo gen).

### Ejercicio 4: el árbol de la vida

`blastp` de la hemoglobina alfa humana (P69905, 142 aa) contra **nr**, 250 resultados. Como
`qblast` no terminaba (el NCBI dejaba la búsqueda en cola), la búsqueda se lanzó con los mismos
parámetros en la web del NCBI (RID H399K3D1016) y su XML se guardó en `resultados/ej4_blastp_nr.xml`,
que el script lee con `SearchIO`.

**Los 10 mejores resultados:**

| Nº | Secuencia | Especie | Identidad | E-value |
|---|---|---|---|---|
| 1 | AAX29522.1, hemoglobina alfa 2 (parcial) | construcción sintética | 100 % | 3.3·10⁻⁹⁷ |
| 2 | NP_000508.1, hemoglobina alfa (RefSeq) | humano | 100 % | 4.9·10⁻⁹⁷ |
| 3 | 3IA3 cadena B (estructura 3D, PDB) | humano | 100 % | 5.9·10⁻⁹⁷ |
| 4 | AKZ66543.1, hemoglobina alfa 2 mutante | humano | 99.3 % | 8.1·10⁻⁹⁷ |
| 5 | AXY55002.1, hemoglobina alfa 2 mutante | humano | 99.3 % | 9.8·10⁻⁹⁷ |
| 6 | AAN04486.1, hemoglobina alfa-2 | humano | 99.3 % | 1.4·10⁻⁹⁶ |
| 7 | AAF72612.1, alfa-2-globina | humano | 99.3 % | 2.0·10⁻⁹⁶ |
| 8 | SAI82135.1, globina C1 | humano | 100 % | 2.1·10⁻⁹⁶ |
| 9 | XP_030858703.1, hemoglobina alfa | gorila | 99.3 % | 2.5·10⁻⁹⁶ |
| 10 | ABF56145.1, híbrido alfa 1-2 | humano | 99.3 % | 3.9·10⁻⁹⁶ |

**Comentario:**

- **nr es "no redundante" solo en parte:** junta las secuencias idénticas, pero guarda cada variante.
  Por eso 8 de los 10 primeros son la propia hemoglobina humana: la de referencia, una estructura 3D,
  una construcción sintética, mutantes de pacientes (hay cientos de variantes descritas de la
  hemoglobina) y un híbrido de los dos genes *HBA1* y *HBA2*. Solo el 9.º es de otra especie, el
  gorila (99.3 %: 1 aminoácido distinto de 142).
- Todos los E-values son del orden de 10⁻⁹⁶: ninguna coincidencia es casual.
- **Aportación, el mejor resultado de cada especie:** quitando las repeticiones aparecen gorila
  (99.3 %), mono de nariz chata (98.6 %), orangután, gibones, langures, titíes, macacos, mono araña…
  el árbol de los primates. Pero las 250 secuencias no salen de los primates: la menos parecida es un
  lémur (*Varecia variegata*, 87.9 %). nr tiene tantas hemoglobinas de primates que llenan todos los
  resultados.
- **Para ver la evolución en los vertebrados** hay que quitar esa redundancia. Con `--local` el
  script repite la búsqueda contra **Swiss-Prot** (una entrada revisada por proteína y especie): los
  10 primeros siguen siendo primates, pero entre los 250 resultados ya aparecen otros vertebrados,
  hasta una serpiente (*Drymarchon melanurus*, 61 % de identidad, E-value 10⁻⁵⁵). En la web también
  se podría usar el filtro *Organism* con la opción *exclude* para quitar los primates.

## Estructura

```
comun.py                 BLAST online y local, lectura de resultados (SearchIO) y medidas
preparar_bd.py           descarga y prepara las bases de datos locales
ej1_meningitis.py … ej4_arbol_vida.py
resultados/              XML de BLAST, FASTA de las consultas
bases_datos/             bases de datos locales (no se suben a GitHub)
tests/test_hoja3.py      pruebas que no necesitan Internet ni BLAST
```
