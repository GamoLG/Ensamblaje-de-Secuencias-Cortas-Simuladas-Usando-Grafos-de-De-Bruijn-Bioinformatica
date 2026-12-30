# Verkko2 original

Aquí no hay código propio de ensamblaje: se ejecuta el programa de los autores (github.com/marbl/verkko, versión 2.3.2).
Lo propio es la simulación de lecturas y la evaluación.

## Cómo ejecutarlo

Requiere Linux o WSL2 (en Windows: `wsl --install`) y conda.

```
conda create -n verkko -c conda-forge -c bioconda "verkko=2.3.2"
conda activate verkko
curl -L -o chr21.fa https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/homo_sapiens/genome/chr21/sequence/genome.fasta
bash correr_verkko.sh simulado chr21.fa
bash correr_verkko.sh ecoli
```

## Resultado de `simulado` (carpeta resultado/)

Datos: 2 Mb reales del cromosoma 21 humano, convertidos en diploide (0.15 % de diferencias), con telómeros añadidos, una
copia repetida de 40 kb y un tramo de 250 kb idéntico en ambos haplotipos. Lecturas simuladas: HiFi de 15 kb a 25x por
haplotipo, ONT de 100 kb a 15x por haplotipo y 500,000 pares Hi-C.

| | Contigs | Mayor (nt) | De telómero a telómero |
|---|---|---|---|
| Verkko2 antes de usar Hi-C | 5 | 911,750 | 0 de 2 |
| Verkko2 con Hi-C | 2 | 2,010,799 | 2 de 2, sin huecos |

Error de Hamming 0 %, sin k-mers erróneos y completitud de 100 %. Cada haplotipo mide 1 nt menos que el real.
Tiempo: 818 s con 2 CPU y 8 GB de RAM más memoria de intercambio, incluidas la simulación y la evaluación.

`grafo.gfa` se puede abrir con Bandage: muestra burbuja, tramo homocigoto y burbuja. `faseo_kernighan_lin.log` es el
registro del faseo de Verkko2.

## Lo que hay que decir

- El programa es el real, pero estas lecturas son simuladas. Son más fáciles que las reales: no tienen los errores
  sistemáticos en homopolímeros ni las variaciones de cobertura de un secuenciador.
- Esta región no incluye rDNA. El cruce del rDNA con Hi-C se muestra en Mini-Verkko2.
- `ecoli` usa lecturas reales, pero es una bacteria haploide: no hay haplotipos ni Hi-C. No se pudo probar esa opción
  al preparar el proyecto porque el servidor de los datos estaba bloqueado.
