# Revisión del código proporcionado (Actividad 1)

Archivos revisados: `provided/procesar_datos.py` y `provided/generar_animacion.py`, descargados de la
web del curso y ejecutados **sin modificar** (SHA-256 en `data/oficial/SHA256SUMS_provided.txt`).
Entorno: Python 3.12, Biopython, NumPy, matplotlib y Pillow instalados con `uv sync`.

## 1. `procesar_datos.py`

**Entradas.** Cinco registros GenBank en `genbank/sequence_<ACC>.gb` (rutas relativas a la carpeta del
script): NC_012920.1 (*Homo sapiens*), NC_001643.1 (*Pan troglodytes*), NC_001645.1 (*Gorilla gorilla*),
NC_001646.1 (*Pongo pygmaeus*), NC_002082.1 (*Hylobates lar*).

**Dependencias.** Biopython (`SeqIO`, `Align.PairwiseAligner`, `Seq`, `SeqRecord`, `Phylo`) y la
biblioteca estándar (`csv`, `json`, `io`, `pathlib`).

**Salidas.** `validacion-cox1.csv`, `secuencias-cox1.fasta`, `alineamiento-cox1.fasta`,
`distancias.csv`, `diferencias.csv`, `iteraciones-upgma.csv`, `arbol-upgma.nwk`, `resultados.json`.

| Etapa | Líneas | Qué hace y para qué |
|---|---|---|
| Extracción y validación de COX1 | 10–24 | Lee cada GenBank, comprueba accesión y organismo, toma la **única** CDS cuyo gen es COX1/COI/MT-CO1, extrae la secuencia (respetando la hebra), exige alfabeto ACGT, longitud múltiplo de 3 y **ningún codón de parada interno** al traducir con el código genético mitocondrial de vertebrados (tabla 2). Garantiza que se comparan genes homólogos, completos y con marco de lectura correcto. Resultado: 1542, 1542, 1551, 1551 y 1542 nt, 0 N, 0 paradas internas. |
| Alineamiento | 27–48 | Alineamiento múltiple **anclado a la referencia humana**: cada secuencia se alinea globalmente con la humana (`PairwiseAligner`, match 2, mismatch −1, apertura −6, extensión −0,5); las inserciones respecto a la referencia se fusionan en columnas compartidas rellenando con huecos. Comprueba que todas las filas miden lo mismo y que al quitar los huecos se recupera la secuencia original. Resultado: 1560 columnas. Sirve para comparar posiciones homólogas antes de contar diferencias. |
| Distancia p | 49–61 | Para cada par cuenta las columnas en las que **ambas** secuencias tienen A/C/G/T (eliminación por pares de huecos) y calcula p = diferencias / posiciones comparables. Escribe la matriz y el detalle (p. ej. humano–chimpancé 134/1542 = 0,0869). |
| UPGMA | 62–77 | Agrupamiento jerárquico (detalle abajo). Escribe Newick e iteraciones y comprueba que el árbol es **ultramétrico** (todas las hojas a la misma profundidad, tolerancia 10⁻⁷). |
| Exportación | 78–79 | `resultados.json` con nombres, validación, MSA, instantáneas de la matriz, pasos y Newick (entrada de la animación). |

### Bucle principal de UPGMA (líneas 62–73)

```python
clusters = {n: {'members': [n], 'height': 0., 'newick': ...}}        # 62  un grupo por especie
while len(clusters) > 1:                                              # 63  bucle principal
    key = min(dists, key=lambda k: (dists[k], tuple(sorted(k))))      # 66  SELECCIÓN
    x, y = sorted(key); d = dists[key]; h = d/2                        # 66  altura del nodo
    nd = {z: (|x|·d(x,z) + |y|·d(y,z)) / (|x|+|y|) for z ...}          # 67  RECÁLCULO
    nw = f"({x}:{h - h_x},{y}:{h - h_y})"                              # 69  RAMAS
    ... se eliminan x, y y se añade el nuevo grupo G_k con altura h    # 70–72
```

* **Selección de los grupos.** Se busca la pareja de grupos con **distancia mínima** en el diccionario
  `dists` (claves `frozenset` de dos grupos). Los empates se rompen de forma determinista por el orden
  alfabético de los nombres (`tuple(sorted(k))`).
* **Recálculo de distancias.** La distancia del nuevo grupo a cualquier otro grupo *z* es la **media
  ponderada por el número de miembros** de las distancias de los dos grupos fusionados
  (equivale a la media de todas las distancias entre hojas: *average linkage*, la "A" de UPGMA).
* **Longitudes de rama.** El nuevo nodo se coloca a altura *h = d/2*; la rama de cada hijo mide
  *h − altura(hijo)* (las hojas tienen altura 0). Por construcción todas las hojas quedan a la misma
  distancia de la raíz (árbol ultramétrico), lo que encarna la hipótesis de **reloj molecular**.

Pasos obtenidos: Homo+Pan (d 0,08690, h 0,04345) → G1+Gorilla (0,10473; 0,05237) →
G2+Pongo (0,14635; 0,07317) → G3+Hylobates (0,15045; 0,07523).

### Observaciones de la revisión

* El código está muy compactado (varias sentencias por línea), lo que dificulta la lectura, pero es
  determinista y está protegido con `assert` en cada etapa.
* Los extremos 3′ de *Gorilla* y *Pongo* tienen 9 nt adicionales respecto a la referencia humana; el
  alineamiento anclado los coloca en columnas distintas (1538–1546 frente a 1548–1556), de modo que
  **nunca se comparan entre sí** y todas las parejas tienen exactamente 1542 posiciones comparables.
  Es una consecuencia del anclaje a una única referencia, no un error; afecta sólo al extremo del gen.
* El alineamiento no tiene en cuenta los codones (un indel podría romper el marco) y la distancia p no
  corrige sustituciones múltiples; ambos puntos se discuten en el informe como limitaciones.
* Las rutas dependen de la carpeta del script (`ROOT = Path(__file__).parent`): las salidas se escriben
  junto al script. Por eso se ejecuta dentro de `provided/` y las salidas se copian a `data/generado/`.

La ejecución local produce un `distancias.csv` y un `arbol-upgma.nwk` **idénticos** (salvo fin de
línea) a los publicados en la web del curso (`data/oficial/`).

## 2. `generar_animacion.py`

**Entradas.** `resultados.json` y `arbol-upgma.nwk` (salidas del primer script).
**Dependencias.** matplotlib (backend `Agg`), NumPy, Pillow, Biopython (`Phylo.read`/`Phylo.draw`).
**Salidas.** `imagenes/construccion-upgma.gif` (fotogramas: secuencias, ventana del alineamiento,
matriz de distancias, los 4 pasos de UPGMA con la pareja fusionada resaltada y las distancias
actualizadas, y el árbol final) e `imagenes/arbol-upgma.png`.

**Propósito (visualización).** Hacer visible y didáctico el flujo: qué datos entran, cómo se
comparan las posiciones homólogas, qué pareja se elige en cada paso de UPGMA y cómo cambia la matriz.

Se ejecutó sin errores con matplotlib reciente: el script ya contempla la ausencia de
`canvas.tostring_rgb` usando `buffer_rgba`, así que **no fue necesario modificarlo**.
