"""Ejecuta todo sin interfaz y genera resultados/reporte.html. Uso: python demo.py"""
import json
import os

from nucleo import euler, visual
from nucleo.io_fasta import FASTA_LOCAL, guardar_fasta, leer_fasta
from nucleo.pipeline import ejecutar, tabla


def main():
    base, nombre = leer_fasta(FASTA_LOCAL)
    print(f"Secuencia {nombre}: {len(base):,} nt\n\n--- Parte 1: ensamblaje euleriano ---")
    frag, ini = euler.elegir_fragmento(base, 300)
    r1 = euler.ensamblar(frag)
    print(f"Fragmento de {len(frag)} nt desde la posición {ini}. {r1['mensaje']}")
    print(f"Similitud: {euler.texto_similitud(frag, r1['secuencia'])}\n\n--- Parte 2: Mini-Verkko2 ---")
    r2 = ejecutar(base, avisar=print)
    print("\n" + tabla(r2))
    p = os.path.join(visual.SALIDA, "experimento.json")
    exp = json.load(open(p, encoding="utf-8")) if os.path.exists(p) else None
    print("\nReporte:", visual.reporte(r1, r2, exp))
    guardar_fasta(r2["final"], os.path.join(visual.SALIDA, "ensamblaje_final.fasta"))


if __name__ == "__main__":
    main()
