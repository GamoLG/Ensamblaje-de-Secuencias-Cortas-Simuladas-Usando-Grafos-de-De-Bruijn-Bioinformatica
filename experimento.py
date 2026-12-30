"""
Repite el ensamblaje con muchos genomas simulados y mide cuánto Hi-C hace falta.
Uso: python experimento.py [n_genomas]      (20 por defecto, unos minutos)
"""
import json
import os
import sys
from multiprocessing import Pool

from nucleo import visual
from nucleo.io_fasta import FASTA_LOCAL, leer_fasta
from nucleo.pipeline import ETAPAS, ejecutar
from nucleo.simulador import Config

PARES = [1000, 3000, 10000, 40000]


def correr(arg):
    semilla, pares = arg
    r = ejecutar(leer_fasta(FASTA_LOCAL)[0], Config(semilla=semilla, pares_hic=pares))
    m = r["metricas"][ETAPAS[-1]]
    # "correcto" = T2T, de un solo cromosoma y con al menos 99 % de marcadores de un haplotipo
    bien = sum(d["t2t"] and d["pureza"] >= 0.99 for d in m["detalle"])
    return dict(semilla=semilla, pares=pares, t2t=m["t2t"], t2t_correctos=bien, hamming=m["hamming"],
                n50={e: r["metricas"][e]["n50"] for e in ETAPAS})


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    nb = min(n, 10)
    media = lambda xs: sum(xs) / len(xs)
    tareas = [(s, PARES[-1]) for s in range(101, 101 + n)] + \
             [(s, p) for p in PARES[:-1] for s in range(101, 101 + nb)]
    filas = []
    with Pool() as p:
        for f in p.imap(correr, tareas):
            filas.append(f)
            print(f"genoma {f['semilla']}, {f['pares']:>6,} pares: {f['t2t_correctos']}/4 T2T correctos, "
                  f"Hamming {f['hamming']:.2f} %", flush=True)
    rep = filas[:n]
    exp = dict(
        repeticiones=dict(n=n, completos=sum(f["t2t_correctos"] == 4 for f in rep),
                          n50_medio={e: round(media([f["n50"][e] for f in rep])) for e in ETAPAS}),
        n_barrido=nb,
        barrido_hic=[dict(pares=p, t2t_correctos=media([f["t2t_correctos"] for f in g]),
                          hamming=media([f["hamming"] for f in g]))
                     for p in PARES for g in [[f for f in filas if f["pares"] == p][:nb]]],
        filas=filas)
    ruta = os.path.join(visual.SALIDA, "experimento.json")
    os.makedirs(visual.SALIDA, exist_ok=True)
    with open(ruta, "w", encoding="utf-8") as f:
        json.dump(exp, f, indent=1, ensure_ascii=False)
    print(f"\n{exp['repeticiones']['completos']} de {n} genomas completos. Guardado en {ruta}")


if __name__ == "__main__":
    main()
