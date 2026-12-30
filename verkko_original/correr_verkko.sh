#!/usr/bin/env bash
# Ejecuta el Verkko2 ORIGINAL (github.com/marbl/verkko). Linux o WSL2, con conda o mamba.
#
# Instalar una sola vez:
#   conda create -n verkko -c conda-forge -c bioconda "verkko=2.3.2"
#   conda activate verkko && pip install numpy
#
# Uso:
#   bash correr_verkko.sh simulado chr21.fa      2 Mb diploides del cromosoma 21, con Hi-C
#   bash correr_verkko.sh ecoli                  lecturas REALES de E. coli (prueba oficial)
#
# MEM y CPU se pueden cambiar: MEM=16 CPU=4 bash correr_verkko.sh ecoli
set -euo pipefail
AQUI="$(cd "$(dirname "$0")" && pwd)"
MEM="${MEM:-18}"; CPU="${CPU:-2}"

case "${1:-}" in
  simulado)
    [ -n "${2:-}" ] || { echo "Falta la ruta de chr21.fa"; exit 1; }
    python "$AQUI/simular_lecturas.py" "$2" datos_simulados
    # --no-consensus-bam omite un archivo auxiliar que falla cuando queda una lectura suelta
    verkko -d asm_simulado --no-consensus-bam --local-memory "$MEM" --local-cpus "$CPU" \
      --hifi datos_simulados/hifi.fastq.gz --nano datos_simulados/ont.fastq.gz \
      --hic1 datos_simulados/hic_R1.fastq.gz --hic2 datos_simulados/hic_R2.fastq.gz
    python "$AQUI/evaluar.py" asm_simulado datos_simulados ;;
  ecoli)
    mkdir -p datos_ecoli
    BASE=https://obj.umiacs.umd.edu/sergek/shared
    curl -L -C - -o datos_ecoli/hifi.fastq.gz "$BASE/ecoli_hifi_subset24x.fastq.gz"
    curl -L -C - -o datos_ecoli/ont.fastq.gz "$BASE/ecoli_ont_subset50x.fastq.gz"
    verkko -d asm_ecoli --no-consensus-bam --local-memory "$MEM" --local-cpus "$CPU" \
      --hifi datos_ecoli/hifi.fastq.gz --nano datos_ecoli/ont.fastq.gz
    ls -l asm_ecoli/assembly.fasta ;;
  *) sed -n '2,14p' "$0"; exit 1 ;;
esac
