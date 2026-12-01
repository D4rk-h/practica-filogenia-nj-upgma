# Práctica A · Reconstrucción filogenética: Neighbor-Joining propio frente a UPGMA

Gen mitocondrial **COX1** de cinco primates (*Homo sapiens*, *Pan troglodytes*, *Gorilla gorilla*,
*Pongo pygmaeus*, *Hylobates lar*). Se revisa y ejecuta el código proporcionado (procesamiento de
GenBank, alineamiento, distancia p y UPGMA), se implementa **Neighbor-Joining desde cero** y se
comparan ambos métodos, contrastando el NJ propio con `Bio.Phylo.TreeConstruction.DistanceTreeConstructor.nj`.

El informe está en [`docs/informe.pdf`](docs/informe.pdf) (fuente: [`docs/informe.md`](docs/informe.md));
la revisión detallada del código proporcionado, en [`docs/revision_codigo.md`](docs/revision_codigo.md).

## Reproducir

Requiere [uv](https://docs.astral.sh/uv/).

```bash
uv sync                                   # crea .venv e instala dependencias desde uv.lock
uv run pytest                             # 16 tests (validación, matriz conocida, COX1, Newick/RF, UPGMA)

# 1) Código proporcionado (sin modificar): GenBank -> COX1 -> alineamiento -> distancias -> UPGMA
cd provided
uv run python procesar_datos.py           # lee genbank/sequence_<ACC>.gb
uv run python generar_animacion.py        # necesita resultados.json y arbol-upgma.nwk
cd ..

# 2) NJ propio, contraste con Biopython y comparación con UPGMA (notebooks con salidas guardadas)
uv run python -m ipykernel install --user --name filogenia
uv run jupyter nbconvert --to notebook --execute --inplace notebooks/*.ipynb
```

Regenerar el informe (HTML → PDF con Edge headless; DOCX con pandoc):

```bash
uv run --with markdown python docs/build_informe.py
cd docs && uv run --with pypandoc_binary python -c "import pypandoc; pypandoc.convert_file('informe.md','docx',outputfile='informe.docx')"
```

Los registros GenBank ya están en `provided/genbank/`; se descargaron de NCBI con:

```bash
for acc in NC_012920.1 NC_001643.1 NC_001645.1 NC_001646.1 NC_002082.1; do
  curl -sL "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=gb&retmode=text" \
       -o "provided/genbank/sequence_${acc}.gb"
done
```

## Estructura y autoría

| Ruta | Autoría | Contenido |
|---|---|---|
| `provided/procesar_datos.py`, `provided/generar_animacion.py` | **Proporcionado** (curso, sin modificar; SHA-256 en `data/oficial/SHA256SUMS_provided.txt`) | Extracción/validación COX1, alineamiento, distancia p, UPGMA, animación |
| `provided/genbank/` | Datos públicos NCBI | 5 registros GenBank |
| `data/distancias.csv`, `data/arbol-upgma.nwk` | Salida del código proporcionado | Entrada del NJ y UPGMA de referencia |
| `data/generado/` | Salida del código proporcionado | Todas las salidas de la ejecución (CSV, FASTA, JSON, PNG, GIF) |
| `data/oficial/` | Copia de la web del curso | Para comprobar que la ejecución local coincide |
| `src/filogenia/matrix.py` | **Propio** | Lectura y validación de la matriz (cuadrada, simétrica, diagonal 0, no negativa, con tolerancia) |
| `src/filogenia/nj.py` | **Propio** | Neighbor-Joining: matriz Q, selección del par, ramas, actualización, unión final, registro de iteraciones |
| `src/filogenia/tree.py` | **Propio** | Árbol, Newick (escritura y parser), biparticiones, Robinson-Foulds, distancias patrísticas |
| `src/filogenia/upgma.py` | **Propio** | Reimplementación de UPGMA sólo para comprobar/comparar (el oficial es el proporcionado) |
| `src/filogenia/plot.py` | **Propio** | Dibujo no enraizado (ángulos iguales) y enraizado (filograma) con matplotlib |
| `tests/` | **Propio** | pytest |
| `notebooks/01_verificacion_nj.ipynb` | **Propio** | Verificación con matriz aditiva de solución conocida |
| `notebooks/02_cox1_nj_vs_upgma.ipynb` | **Propio** | NJ sobre COX1, contraste con Biopython, comparación con UPGMA |
| `results/` | Generado por los notebooks | `arbol-nj.nwk`, `arbol-nj-biopython.nwk`, `iteraciones-nj.{csv,txt}`, figuras, tablas |
| `docs/` | **Propio** | Revisión del código e informe |

## Bibliotecas

NumPy (matrices), pandas (lectura CSV y tablas), matplotlib (figuras), Biopython (lo usa el código
proporcionado; en el código propio **sólo** se usa en la celda de contraste del notebook 02),
Pillow (GIF del código proporcionado), Jupyter/nbconvert y pytest (desarrollo).
Ningún módulo de `src/filogenia` importa Biopython ni llama a una función de NJ de biblioteca
(lo comprueba `tests/test_nj.py::test_own_code_does_not_use_library_nj`).

## Resultado principal

```
NJ propio : (((Pongo_pygmaeus:0.074902724,Hylobates_lar:0.078145266):0.019049935,Gorilla_gorilla:0.052285992):0.008998054,Homo_sapiens:0.044990272,Pan_troglodytes:0.041909858);
UPGMA     : ((((Homo_sapiens:0.043450065,Pan_troglodytes:0.043450065):0.008916991,Gorilla_gorilla:0.052367056):0.020806312,Pongo_pygmaeus:0.073173368):0.002053610,Hylobates_lar:0.075226978);
```

RF(NJ propio, NJ Biopython) = 0 y máx |Δ distancia entre hojas| = 7·10⁻¹⁰; RF(NJ, UPGMA) = 0
(misma topología no enraizada, distinta raíz y longitudes de rama).
