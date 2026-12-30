# Mini-Verkko2: ensamblaje con grafos de De Bruijn

- **Parte 1, camino euleriano:** cumple el enunciado y el plan de proyecto.
- **Parte 2, Mini-Verkko2:** replica a escala reducida los cinco pasos de Verkko2 sobre un genoma diploide simulado.
- **Genoma completo con Hi-C (pestaña 3):** cromosomas reales enteros de la levadura, dos haplotipos, los cinco pasos de Verkko2.
- **Bacterias (pestaña 4):** ensambla entero un genoma de una sola copia, hasta 6 millones de letras.
- **Verkko2 original:** ejecuta el programa de los autores sobre 2 Mb del cromosoma 21 humano. Ver `verkko_original/LEEME.md`.

## Cómo ejecutarlo

```
pip install -r requirements.txt
python main.py             # interfaz
python demo.py             # sin interfaz: genera resultados/reporte.html
python genoma_diploide.py   # cromosomas I, III, VI y XII con Hi-C (unos 4 minutos)
python genoma_completo.py datos/NC_018507.1_Portiera.fasta   # genoma bacteriano entero
python experimento.py 20   # repite con 20 genomas (unos minutos)
python -m pytest tests     # pruebas
```

Python 3.10 o superior. En Linux, Tkinter se instala aparte: `sudo apt install python3-tk`.
Incluye el genoma real del fago lambda (NCBI NC_001416.1, 48,502 nt), así que funciona sin internet.
La Parte 2 necesita una secuencia de al menos 47,200 nt.

## Enunciado y código

| Pedido | Dónde está |
|---|---|
| Descargar secuencia de NCBI | `io_fasta.descargar_ncbi` |
| Lecturas con solapamiento de 21 nt | `euler.simular_lecturas` |
| K-mers | `euler.extraer_kmers` |
| Construir y ver el grafo | `euler.construir_grafo`, `visual.fig_grafo` |
| Recorrido euleriano en pantalla | `euler.hierholzer`, `visual.fig_recorrido` |
| Reconstruir y comparar | `euler.reconstruir`, `euler.similitud` |

### ¿Por qué la similitud da 100 %?

No es redondeo: el programa solo escribe 100 % si las dos secuencias son idénticas, y muestra como control cuánto daría
con una sola letra cambiada (99.6666 % en 300 nt). Da 100 % porque es el caso ideal: lecturas sin errores, que cubren
todo el fragmento, y un fragmento sin trozos de 20 letras repetidos. Ahí existe un único camino euleriano.

Para ver un caso realista, la pestaña 1 permite simular errores de lectura. Media de 20 fragmentos de 300 nt:

| Error de lectura | Copias de cada lectura | Similitud base a base (la del plan) | Similitud alineada | Exactas |
|---|---|---|---|---|
| 0 % | 1 | 100.0 % | 100.0 % | 20 de 20 |
| 0.5 % | 1 | 26.9 % | 48.5 % | 0 de 20 |
| 1 % | 1 | 9.6 % | 32.0 % | 0 de 20 |
| 1 % | 5 | 83.5 % | 92.2 % | 15 de 20 |
| 1 % | 10 | 100.0 % | 100.0 % | 20 de 20 |
| 3 % | 20 | 65.8 % | 84.1 % | 8 de 20 |

Un error crea ramas falsas y rompe el camino euleriano; entonces se entrega el tramo más largo sin bifurcaciones. Con
varias copias, los k-mers vistos pocas veces se descartan por ser errores. La similitud principal es la del plan:
bases coincidentes en la misma posición entre la longitud máxima. La alineada (distancia de edición) es un
complemento, porque la primera cuenta como error todo lo que queda desplazado.

En el dibujo del grafo, dos líneas que se cruzan no son una bifurcación: las bifurcaciones reales salen en naranja.

## Verkko2 y este proyecto

| Paso | Verkko2 | Aquí | Archivo |
|---|---|---|---|
| 1. Datos | HiFi, ONT ultralargas, Hi-C | LA de 1.5 kb, UL de 6 kb y pares Hi-C simulados | `simulador.py` |
| 2. Grafo | Corrección, grafo multiplex, lecturas UL | Corrección por k-mers, k = 101, duplicación de nodos que una lectura atraviesa | `grafo.py` |
| 3. Faseo | MashMap3, Hi-C, Kernighan-Lin | K-mers compartidos, Hi-C, Kernighan-Lin propio | `faseo.py` |
| 4. Rutas y andamios | Rukki y enlaces Hi-C en los extremos | La misma idea, simplificada | `andamiaje.py` |
| 5. Resultado | Contigs, andamios y consenso | FASTA final, sin consenso | `pipeline.py` |

**Reglas tomadas del artículo:** penalización de -10 veces el peso máximo entre homólogos; homólogo si supera 1.5 veces
a la segunda opción y cubre más de 1/3 de un nodo; nodo corto asignado si un haplotipo gana 2.5 veces; andamio si ambos
extremos se eligen entre sí con razón de 1.5; bonificación de 3 veces por cercanía en el grafo; se descartan lecturas
Hi-C con más de 5 ubicaciones; nunca se borra la última punta, porque puede ser un telómero.

**Del segundo artículo (Li y Durbin):** corrección de errores antes del grafo, limpieza de puntas y burbujas, y las
métricas N50, QV y completitud por k-mers.

## Genoma completo con Hi-C (lo más cercano a los artículos)

**Organismo:** levadura *S. cerevisiae* (referencia R64), que en la naturaleza puede ser diploide. Su cromosoma XII tiene
un arreglo de rDNA que ningún tipo de lectura atraviesa, el mismo problema de los cromosomas acrocéntricos humanos.

**Qué es real y qué es simulado:** los cromosomas son reales y completos. Se simulan el segundo haplotipo (1 variante
cada 300 letras), las lecturas, las puntas teloméricas, el número de copias de rDNA (14 a 18) y un tramo de 100 kb
idéntico en ambos haplotipos en los cromosomas de más de 600 kb.

| Paso | Verkko2 | Aquí (`motor.py`, `diploide.py`) |
|---|---|---|
| 1. Datos | HiFi, ONT ultralargas, Hi-C | LA 15 kb a 25x, UL 50 kb a 15x, Hi-C 20x; de las dos hebras |
| 2. Grafo | Corrección, multiplex, lecturas UL | Corrección, De Bruijn k = 101, puentes con LA y con UL |
| 3. Homología | Coincidencias grandes; haplotipo si supera 1.5 veces a la segunda y 1/3 del nodo | Igual, con k-mers compartidos |
| 3. Faseo | Pares únicos, homólogos a -10 veces el peso máximo, Kernighan-Lin por componente | Igual |
| 4. Rutas | Rukki, homocigotos por cobertura | Versión simplificada |
| 4. Andamiaje | 4 orientaciones, 1/alineamientos, x3 y x5, razón 1.5, respaldo con pares únicos | Igual, más un filtro de ruido de fondo |
| 5. Evaluación | T2T, QV, Hamming, switch | Igual, con k-mers de 31 |

**Resultado con los 16 cromosomas** (32 moléculas, 24.4 millones de letras, semilla 7):

| Etapa | Piezas | N50 (nt) | Cromosomas completos |
|---|---|---|---|
| Lecturas cortas (k = 21) | 129,998 | 338 | 0 de 32 |
| LA | 2,980 | 431,631 | 11 de 32 |
| LA + UL | 2,980 | 431,631 | 11 de 32 |
| + Faseo con Hi-C | 40 | 746,377 | 24 de 32 |
| + Andamiaje con Hi-C | 33 | 925,031 | **29 de 32**, 24 sin huecos |

Error de Hamming 0.000 % y ninguna mezcla de cromosomas. Tardó 30 minutos y usó 6.1 GB de RAM. Quedaron incompletos
IX_h1 y X_h1, que comparten unas 20,000 letras en una punta, y XV_h1.
Con I, III, VI y XII: 8 de 8 en unos 4 minutos y 2.5 GB. Reportes en `resultados/`.

**Límites que conviene decir**

- Las lecturas UL no mejoraron la tabla: en la levadura casi todas las repeticiones son más cortas que una lectura LA.
  Su utilidad se ve en la pestaña 2 y en *Haemophilus* (pestaña 4).
- El tamaño de los huecos es un promedio estimado por cobertura, no una medida de cada hueco.
- Los errores simulados en LA son solo sustituciones. No hay compresión de homopolímeros ni consenso final.
- El genoma completo de 16 cromosomas se midió con una sola semilla.
- "Haplotipo 1" es una etiqueta arbitraria en cada componente: sin datos de los padres no se sabe cuál es cuál.

## Bacterias: genoma de una sola copia

Aquí no se toma un trozo ni se inventa una estructura: se simulan lecturas de la secuencia entera y se ensambla.
Usa lecturas LA de 10 kb (25x, 0.1 % de error) y UL de 50 kb (15x, 1.5 % de error). Código: `completo.py` y `grafo.puentear`.

| Genoma real | Tamaño (nt) | Lecturas cortas | Con LA | Con LA + UL | Tiempo |
|---|---|---|---|---|---|
| *Portiera aleyrodidarum* (incluido) | 358,242 | 669 piezas | 1 | **1** | 20 s |
| *Haemophilus influenzae* (incluido) | 1,890,469 | 1,422 piezas | 36 | **1** | 2 min |
| *Bacteroides fragilis* NZ_CP069563.1 | 5,150,703 | 2,713 piezas | 1 | **1** | unos 8 min, 2.3 GB de RAM |

En los tres, la pieza final es idéntica al genoma original base a base. *Haemophilus* se probó con 6 semillas y
*Portiera* con 3, siempre con el mismo resultado; *Bacteroides*, con una.

**Cómo resuelve las repeticiones:** un nodo largo con cobertura normal aparece una sola vez en el genoma. Si varias
lecturas salen de un nodo único y el siguiente que tocan es otro, van seguidos, y la lectura dice qué copia de la
repetición hay en medio. Si las lecturas no dan una respuesta clara, no se une.

**Límites:** no hay faseo ni Hi-C, porque una bacteria tiene una sola copia de su genoma. Solo se lee la primera
secuencia del FASTA, así que los plásmidos se ensamblan aparte. Las lecturas son simuladas y de una sola hebra.
Más de 6 millones de letras requiere el Verkko2 original.

## Qué no replica (decirlo si preguntan)

- Los datos son simulados y el genoma de Mini-Verkko2 mide 142 kb, no 6 Gb. Los resultados no se comparan con los 39 de 46 del artículo.
- En las pestañas 1, 2 y 4 las lecturas vienen de una sola hebra. La pestaña 3 sí usa las dos.
- No hay compresión de homopolímeros, consenso final ni la bonificación de 5 veces por homología con un tercer camino.
- El rDNA queda como hueco con tamaño estimado por cobertura, igual que el hueco típico de Verkko2.
- La Parte 1 usa lecturas sin errores y k-mers sin multiplicidad, como dice el plan.

## Qué mejora frente al proyecto anterior

| Proyecto anterior | Ahora |
|---|---|
| Perdía el final si (L - 30) no era múltiplo de 9: con 1000 nt devolvía 993 | La longitud se ajusta sola |
| Ante una repetición mayor que k lanzaba un error | Verifica el balance e informa la causa; la Parte 2 resuelve repeticiones |
| Usaba `nx.eulerian_path` | Hierholzer propio |
| El recorrido era solo texto | Animación paso a paso |
| Similitud dividida entre la longitud original | Base a base entre la longitud máxima, como dice el plan, sin redondear hacia arriba |
| Sin errores de lectura, haplotipos ni pruebas | Los tres incluidos |

## Resultados

Semilla 7, que es la que trae la interfaz:

| Etapa | Piezas | N50 (nt) | T2T |
|---|---|---|---|
| Lecturas cortas (k = 21) | 303 | 556 | 0 de 4 |
| LA | 36 | 3,947 | 0 de 4 |
| LA + UL | 21 | 10,961 | 0 de 4 |
| + Faseo con Hi-C | 8 | 25,687 | 0 de 4 |
| + Andamiaje con Hi-C | 4 | 40,144 | 4 de 4 |

Con las semillas 101 a 120, no usadas al depurar, 20 de 20 genomas quedaron completos con 40,000 pares Hi-C. Con menos
pares empeora (10 genomas por punto): 3.6 de 4 cromosomas con 10,000; 2.0 con 3,000; 0.1 con 1,000. Todas las semillas
parten del mismo fago lambda; cambian el fragmento, las variantes, el rDNA y las lecturas.

## Guion para exponer (unos 8 minutos)

1. Pestaña 1: ensamblar 300 nt, mostrar grafo y recorrido (100 %). Repetir con 1 % de error y 1 copia (falla) y con 10 copias (se recupera).
2. "Límite: repeticiones": dos secuencias distintas con los mismos k-mers. El camino euleriano no puede elegir.
3. Pestaña 2: ejecutar los 5 pasos.
4. "Grafo por etapas": las LA separan variantes cercanas, las UL resuelven la repetición entre cromosomas, el rDNA sigue enredado.
5. "Faseo": los homólogos caen en lados opuestos de la línea.
6. "Andamios": Hi-C cruza el rDNA y cada cromosoma queda de telómero a telómero.
7. "Comparación": cuánto aporta cada tipo de dato.
8. Pestaña 3: ensamblar I y VI en vivo (alrededor de 1 minuto) y mostrar `reporte_levadura_16_cromosomas.html` con los 32 cromosomas.

**Preguntas probables**

- *¿Por qué k impar?* Un k-mer impar nunca es igual a su complemento inverso.
- *¿Por qué penalizar homólogos?* Son casi idénticos, así que las lecturas pueden asignarse mal entre ellos, y se sabe que van en haplotipos distintos.
- *¿Por qué A_h1 y B_h2 pueden quedar en el mismo grupo?* Sin datos de los padres, "haplotipo 1" es una etiqueta arbitraria en cada cromosoma. Lo que importa es que cada cromosoma no se mezcle por dentro.
- *¿El programa hace trampa con el genoma original?* No. Se usa solo para evaluar y para dibujar.
- *¿Por qué el QV sale "sin errores"?* Ningún k-mer del resultado falta en el genoma simulado. Con datos reales no sería así.

## Referencias

- *Verkko2 integrates proximity-ligation data with long-read De Bruijn graphs for efficient telomere-to-telomere genome assembly, phasing, and scaffolding.* bioRxiv 2024.12.20.629807.
- Li, H. y Durbin, R. *Genome assembly in the telomere-to-telomere era.* PMC10462168.
