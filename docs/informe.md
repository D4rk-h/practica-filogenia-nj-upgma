# Práctica A: reconstrucción filogenética
## Neighbor-Joining propio frente a UPGMA · gen mitocondrial COX1 de cinco primates

**Autor:** Pablo Herrera · **Fecha:** diciembre de 2026 ·
**Repositorio:** <https://github.com/D4rk-h/practica-filogenia-nj-upgma>

## 1. Objetivo, entorno y autoría del código

Se revisa y ejecuta el código proporcionado (procesamiento de GenBank, alineamiento, distancia p y UPGMA),
se implementa **Neighbor-Joining (NJ) desde cero** sobre la matriz de distancias que genera, se verifica la
implementación y se compara con UPGMA. Todo se reproduce con `uv sync`, `uv run pytest` (16 tests) y dos
notebooks ejecutados con sus salidas guardadas (ver README del repositorio).

**Bibliotecas utilizadas.** NumPy (operaciones con matrices), pandas (lectura del CSV y tablas),
matplotlib (figuras), Biopython (la usa el código proporcionado; en el código propio *sólo* en la celda de
contraste `DistanceTreeConstructor.nj`), Pillow (GIF del código proporcionado), Jupyter/nbconvert y pytest.
Ningún módulo propio importa Biopython ni llama a una función de NJ de biblioteca (lo comprueba un test).

| Código | Autoría | Función |
|---|---|---|
| `provided/procesar_datos.py`, `provided/generar_animacion.py` | **Proporcionado** (sin modificar, SHA-256 registrado) | COX1, alineamiento, distancia p, UPGMA, animación |
| `src/filogenia/matrix.py` · `nj.py` | **Propio** | Lectura/validación de la matriz · algoritmo NJ y registro de iteraciones |
| `src/filogenia/tree.py` · `plot.py` | **Propio** | Árbol, Newick (escritura y parser), biparticiones, Robinson-Foulds, distancias patrísticas · dibujo |
| `src/filogenia/upgma.py` | **Propio** | Reimplementación de UPGMA sólo para comparar (el oficial es el proporcionado) |
| `tests/`, `notebooks/01_verificacion_nj.ipynb`, `notebooks/02_cox1_nj_vs_upgma.ipynb` | **Propio** | Pruebas, verificación y comparación |

## 2. Revisión y ejecución del código proporcionado

**`procesar_datos.py`.** *Entradas:* cinco GenBank (`genbank/sequence_<ACC>.gb`: NC_012920.1, NC_001643.1,
NC_001645.1, NC_001646.1, NC_002082.1), descargados de NCBI. *Dependencias:* Biopython y biblioteca estándar.
*Salidas:* `validacion-cox1.csv`, `secuencias-cox1.fasta`, `alineamiento-cox1.fasta`, `distancias.csv`,
`diferencias.csv`, `iteraciones-upgma.csv`, `arbol-upgma.nwk`, `resultados.json`. Etapas:

* **Extracción/validación de COX1** (l. 10–24): toma la única CDS COX1/COI/MT-CO1 de cada registro, exige
  ACGT, longitud múltiplo de 3 y ninguna parada interna con el código mitocondrial (tabla 2). Asegura que se
  comparan genes homólogos y completos: 1542, 1542, 1551, 1551 y 1542 nt, sin N ni paradas internas.
* **Alineamiento** (l. 27–48): cada secuencia se alinea globalmente con la humana y las inserciones se fusionan
  en columnas comunes (alineamiento múltiple anclado a la referencia): 1560 columnas. Sirve para que cada
  diferencia se cuente entre posiciones homólogas.
* **Distancia p** (l. 49–61): diferencias / posiciones comparables (columnas sin hueco en ambas secuencias);
  p. ej. humano–chimpancé = 134/1542 = 0,08690. Todas las parejas tienen 1542 posiciones comparables.
* **UPGMA** (l. 62–77) y **visualización** (`generar_animacion.py`): a partir de `resultados.json` y
  `arbol-upgma.nwk` dibuja secuencias, ventana del alineamiento, matriz, cada fusión de UPGMA y el árbol final
  (GIF y PNG con matplotlib, Pillow y `Bio.Phylo`), para hacer visible el procedimiento.

**Bucle principal de UPGMA** (`while len(clusters)>1`, l. 63–72). *Selección:* la pareja de grupos con
distancia mínima (`min(dists, key=(distancia, nombres ordenados))`, desempate alfabético). *Recálculo:* la
distancia del grupo nuevo a otro grupo *z* es la media ponderada por tamaño,
(|x|·d(x,z) + |y|·d(y,z)) / (|x|+|y|). *Ramas:* el nodo nuevo se sitúa a altura h = d/2 y cada hijo recibe
h − altura(hijo); por construcción el árbol es ultramétrico, lo que el script comprueba al final.

**Ejecución.** Ambos scripts se ejecutaron sin modificar con `uv run`; `generar_animacion.py` funciona con
matplotlib reciente gracias a su alternativa `buffer_rgba`. `distancias.csv` y `arbol-upgma.nwk` coinciden
exactamente con los publicados en la web del curso. Observaciones: el código es muy compacto (varias
sentencias por línea) pero determinista y protegido por `assert`; los 9 nt extra del extremo 3′ de gorila y
orangután quedan en columnas distintas del alineamiento anclado, por lo que nunca se comparan entre sí.

## 3. Implementación propia de Neighbor-Joining

`read_matrix` lee el CSV y comprueba que filas y columnas coinciden; `validate_matrix` exige matriz cuadrada,
finita, simétrica, diagonal nula y no negativa con tolerancia absoluta 10⁻⁹ (después se simetriza).
`neighbor_joining(D, nombres)` repite mientras haya más de 3 nodos activos:

1. r_i = Σ_k D_ik y **Q_ij = (n−2)·D_ij − r_i − r_j**; se une el par (f, g) con Q mínimo (desempate: primero en
   orden fila-columna; los empates se registran).
2. Ramas nuevas: **L_f = D_fg/2 + (r_f − r_g)/(2(n−2))**, L_g = D_fg − L_f.
3. Distancias al nodo nuevo u: **D_uk = (D_fk + D_gk − D_fg)/2**; u sustituye a f y g.

Con tres nodos se hace la **unión final** a un nodo central (L_a = (D_ab + D_ac − D_bc)/2, etc.); también se
tratan n = 2 y n = 3. El resultado es un árbol **no enraizado** que se escribe en Newick con una trifurcación
basal, se dibuja con un algoritmo de ángulos iguales y cuyo registro (nodos activos, D, r, Q, par, ramas y
distancias nuevas) se guarda en `results/iteraciones-nj.{txt,csv}`. Para comparar árboles se implementaron
biparticiones canónicas, distancia de Robinson-Foulds (RF) y matriz patrística.

## 4. Verificación

**Matriz de resultado conocido** (aditiva, Studier y Keppler, 1988; cinco taxones a–e). En la primera
iteración Q(a,b) = −50 es el mínimo y las ramas valen 2 y 3. El árbol final tiene exactamente las ramas
esperadas (a 2, b 3, ab|cde 3, c 4, abc|de 2, d 2, e 1) y reproduce la matriz con error 0.
**Validación de entrada:** se rechazan matrices no cuadradas, asimétricas, con diagonal no nula, negativas o
con NaN, y se acepta una asimetría de 10⁻¹². **Newick:** dos Newick distintos del mismo árbol (otro orden,
otra raíz) dan RF = 0; una topología distinta, RF = 2.

**COX1.** Registro de iteraciones (valores redondeados; completos en el notebook 02):

| Iter. | Nodos activos | Q mínimo | Par unido | Ramas nuevas | Distancias al nodo nuevo |
|---|---|---|---|---|---|
| 1 | 5 | −0,73476 | Pongo + Hylobates → u1 | 0,07490 · 0,07815 | Homo 0,07036 · Pan 0,07263 · Gorilla 0,07134 |
| 2 | 4 | −0,35246 | u1 + Gorilla → u2 | 0,01905 · 0,05229 | Homo 0,05399 · Pan 0,05091 |
| final | 3 | — | u2, Homo, Pan → centro | 0,00900 · 0,04499 · 0,04191 | — |

En la iteración 2 hay un **empate exacto** Q(u1, Gorilla) = Q(Homo, Pan): con cuatro nodos Q_ij = Q_kl para
pares complementarios, y ambas elecciones dan el mismo árbol no enraizado.

**Contraste con Biopython** (`DistanceTreeConstructor.nj`, sólo en el notebook). Su Newick es distinto en el
texto (orden de hijos, comillas, nodos internos con nombre y raíz con rama 0), por lo que se compara por
estructura: **RF = 0**, máxima diferencia en distancias entre hojas **6,9·10⁻¹⁰** y las siete ramas de la
bipartición coinciden hasta la 9.ª cifra decimal (`results/contraste-biopython.csv`).

## 5. Comparación UPGMA frente a NJ (mismas distancias p)

```
NJ   : (((Pongo:0.07490,Hylobates:0.07815):0.01905,Gorilla:0.05229):0.00900,Homo:0.04499,Pan:0.04191);
UPGMA: ((((Homo:0.04345,Pan:0.04345):0.00892,Gorilla:0.05237):0.02081,Pongo:0.07317):0.00205,Hylobates:0.07523);
```

![Árbol NJ propio (no enraizado) y árbol UPGMA oficial (enraizado y ultramétrico) para COX1.](../results/nj-vs-upgma.png)

| Rama (bipartición) | Homo | Pan | Gorilla | Pongo | Hylobates | Homo+Pan | Pongo+Hylobates |
|---|---|---|---|---|---|---|---|
| NJ | 0,04499 | 0,04191 | 0,05229 | 0,07490 | 0,07815 | 0,00900 | 0,01905 |
| UPGMA (sin raíz) | 0,04345 | 0,04345 | 0,05237 | 0,07317 | 0,07728 | 0,00892 | 0,02081 |

* **Agrupaciones y topología.** Ambos recuperan las mismas biparticiones, {Homo, Pan} y {Pongo, Hylobates}
  (equivalente a {Homo, Pan, Gorilla} frente al resto): **RF = 0**. Si el árbol NJ se enraíza con el gibón
  como grupo externo se obtiene la misma topología enraizada de UPGMA, (((Homo, Pan), Gorilla), Pongo), Hylobates.
* **Enraizado.** UPGMA produce un árbol **enraizado** (la raíz está en el punto medio de la última fusión);
  NJ produce un árbol **no enraizado** y la trifurcación del Newick es sólo una convención de escritura.
  Para comparar sin raíz, las dos ramas que salen de la raíz de UPGMA forman una sola arista: en la tabla, la
  rama terminal de Hylobates es 0,07523 + 0,00205 = 0,07728.
* **Longitudes.** UPGMA impone ramas terminales iguales a Homo y Pan (0,04345) porque las hojas deben estar a
  la misma altura; NJ permite tasas distintas (Homo 0,04499 > Pan 0,04191). Ninguno ajusta exactamente la
  matriz, porque no es aditiva (el test de los cuatro puntos falla hasta en 0,018) ni ultramétrica (hasta
  0,0104): error máximo |d_árbol − D| = 0,0069 (NJ) y 0,0058 (UPGMA); RMSE 0,00356 (NJ) y 0,00365 (UPGMA).

## 6. Reloj molecular: por qué importa y cuándo difieren los métodos

UPGMA supone un **reloj molecular**: todos los linajes acumulan sustituciones a la misma tasa, de modo que la
distancia entre dos taxones es el doble de la edad de su ancestro común y el árbol es ultramétrico. Por eso
siempre une primero el par más próximo y fija las ramas en d/2. **NJ no lo exige**: sólo supone que las
distancias son (aproximadamente) aditivas; la matriz Q corrige cada distancia restando la divergencia media de
cada taxón con el resto (r_i), así que un linaje que evoluciona deprisa no se separa artificialmente de su
pariente, y las ramas de los dos miembros de un par pueden ser distintas. Para una matriz aditiva NJ recupera el
árbol correcto (como en la prueba de la sección 4).

Los dos métodos difieren cuando las **tasas varían entre linajes**: si un taxón evoluciona mucho más rápido que
su grupo hermano, la distancia mínima de la matriz puede corresponder a dos taxones lentos que no son hermanos y
UPGMA los une, mientras NJ los separa correctamente. También pueden diferir cuando las ramas internas son muy
cortas frente al ruido de las distancias. Aquí las tasas son parecidas: la distancia al gibón (grupo externo) va de
0,1446 (gorila) a 0,1550 (chimpancé), y las ramas internas son lo bastante claras como para que coincidan las
topologías; sólo cambian la raíz y las longitudes.

## 7. Limitaciones de las conclusiones

* **Un único gen mitocondrial.** Es un único locus de herencia materna y sin recombinación: da un **árbol del
  gen**, que puede no coincidir con el de las especies (separación incompleta de linajes, especialmente en el
  trío humano–chimpancé–gorila, con ramas internas cortas: 0,009 aquí). 1542 posiciones dan poca resolución.
* **Distancia p.** No corrige **sustituciones múltiples**: subestima las divergencias mayores. Con Jukes-Cantor
  las distancias crecen entre un 6 % (Homo–Pan) y un 12 % (Pan–Hylobates); en este caso la topología NJ no
  cambia (RF = 0), pero las longitudes sí. Tampoco modela sesgo de transiciones, heterogeneidad entre sitios
  ni la saturación de las terceras posiciones de codón.
* **Método y datos.** Sin **bootstrap** no hay medida de apoyo de las ramas; el alineamiento no tiene en cuenta
  los codones y está anclado al humano; NJ da un árbol sin raíz (hace falta un grupo externo) y con sólo cinco
  especies el muestreo es pequeño. Las longitudes son distancias, no tiempos.

## 8. Conclusiones

El código proporcionado se ejecutó sin cambios y reproduce los resultados publicados. La implementación propia
de NJ supera la prueba con matriz de solución conocida y coincide con Biopython (RF = 0, diferencias < 10⁻⁹).
Con las distancias p de COX1, NJ y UPGMA recuperan la misma topología no enraizada, con humano y chimpancé como
grupo hermano y el gorila a continuación; difieren en que UPGMA da un árbol enraizado y ultramétrico y NJ uno no
enraizado con tasas libres. La conclusión está de acuerdo con la filogenia aceptada de los hominoideos, pero
con un solo gen, distancia p y sin bootstrap debe tomarse como ilustración del método y no como prueba.

**Referencias.** Saitou, N. y Nei, M. (1987). *Mol. Biol. Evol.* 4: 406–425. · Studier, J. A. y Keppler,
K. J. (1988). *Mol. Biol. Evol.* 5: 729–731. · Cock, P. J. A. *et al.* (2009). Biopython. *Bioinformatics* 25:
1422–1423. · Materiales del curso: <https://mltechdrawer.github.io/BIO-BIOTEC/bloque2_analisis_secuencias/teoria/filogenetica/>
