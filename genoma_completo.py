"""
Ensambla un genoma completo de virus o bacteria sin abrir la ventana.
Uso: python genoma_completo.py archivo.fasta [--lineal]
"""
import os
import sys

from nucleo import completo, visual
from nucleo.io_fasta import guardar_fasta, leer_fasta


def main():
    args = [a for a in sys.argv[1:] if a != "--lineal"]
    if len(args) != 1:
        raise SystemExit(__doc__)
    gen, nombre = leer_fasta(args[0])
    cfg = completo.ConfigCompleto(circular="--lineal" not in sys.argv)
    r = completo.ejecutar(gen, cfg, lambda t: print(t, flush=True), nombre)
    print("\n" + completo.tabla(r))
    print("\nFigura:", visual.mostrar(visual.fig_completo(r), "genoma_completo", abrir=False))
    guardar_fasta(r["final"], os.path.join(visual.SALIDA, "genoma_completo.fasta"))


if __name__ == "__main__":
    main()
