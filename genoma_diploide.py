"""
Genoma completo diploide con Hi-C, sin abrir la ventana.
Uso:
  python genoma_diploide.py                       cromosomas I, III, VI y XII de la levadura
  python genoma_diploide.py I,III,IX              los que elijas
  python genoma_diploide.py todos                 los 16 (cerca de 1 hora y 8 GB de RAM)
  python genoma_diploide.py todos archivo.fasta   otro genoma: todos sus cromosomas
"""
import os
import sys

from nucleo import diploide, visual
from nucleo.io_fasta import guardar_fasta


def main():
    a = sys.argv[1:]
    if a and a[0] in ("-h", "--help") or len(a) > 2:
        raise SystemExit(__doc__)
    ruta = a[1] if len(a) == 2 else diploide.LEVADURA
    cr = a[0].split(",") if a and a[0] != "todos" else None if a else diploide.PREDETERMINADOS
    if cr is None and ruta == diploide.LEVADURA:
        cr = diploide.ROMANOS
    r = diploide.ejecutar(diploide.leer_cromosomas(ruta, cr), avisar=lambda t: print(t, flush=True))
    print("\n" + diploide.tabla(r))
    print("\nReporte:", visual.reporte_diploide(r))
    for h in (1, 2):
        guardar_fasta([x for x in r["final"] if f"_haplotipo{h}_" in x[0]],
                      os.path.join(visual.SALIDA, f"genoma_haplotipo{h}.fasta"))


if __name__ == "__main__":
    main()
