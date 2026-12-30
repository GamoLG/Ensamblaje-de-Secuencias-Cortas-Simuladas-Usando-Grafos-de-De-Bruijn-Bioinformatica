"""
Compara el ensamblaje del Verkko2 original con el genoma simulado.
Uso: python evaluar.py carpeta_asm carpeta_datos
"""
import math
import os
import sys
from collections import Counter

K = 31
TR = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(TR)[::-1]


def leer(ruta):
    d, n = {}, None
    if os.path.exists(ruta):
        for l in open(ruta):
            if l[0] == ">":
                n = l[1:].split()[0]
                d[n] = []
            else:
                d[n].append(l.strip().upper())
    return {n: "".join(s) for n, s in d.items()}


def kms(s):
    r = rc(s)
    n = len(s)
    for i in range(n - K + 1):
        yield min(s[i:i + K], r[n - i - K:n - i])


def main(asm, datos):
    verdad = leer(f"{datos}/verdad.fasta")
    v = {h: set(kms(s)) for h, s in verdad.items()}
    solo = {"hap1": v["hap1"] - v["hap2"], "hap2": v["hap2"] - v["hap1"]}
    todos = v["hap1"] | v["hap2"]
    print("Genoma real:", {h: f"{len(s):,}" for h, s in verdad.items()})
    vistos = set()
    archivos = [f for f in ("assembly.haplotype1.fasta", "assembly.haplotype2.fasta", "assembly.unassigned.fasta")
                if os.path.exists(f"{asm}/{f}")] or ["assembly.fasta"]
    for f in archivos:
        for n, s in leer(f"{asm}/{f}").items():
            ks = [k for k in kms(s) if "N" not in k]
            err = sum(k not in todos for k in ks)
            vistos.update(ks)
            m = Counter("hap1" if k in solo["hap1"] else "hap2" for k in ks if k in solo["hap1"] or k in solo["hap2"])
            p = 1 - (1 - err / max(len(ks), 1)) ** (1 / K)
            t = lambda x: max(x.count("CCCTAA"), x.count("TTAGGG")) >= 100
            print(f"{f} | {n} | {len(s):,} nt | N: {s.count('N'):,} | marcadores: {dict(m)} | "
                  f"Hamming: {100 * min(m['hap1'], m['hap2']) / max(sum(m.values()), 1):.3f} % | "
                  f"QV: {'sin errores' if err == 0 else round(-10 * math.log10(p), 1)} | "
                  f"telómeros: {t(s[:3000])}, {t(s[-3000:])}")
    print(f"Completitud: {100 * len(vistos & todos) / len(todos):.2f} %")


if __name__ == "__main__":
    main(*sys.argv[1:3])
