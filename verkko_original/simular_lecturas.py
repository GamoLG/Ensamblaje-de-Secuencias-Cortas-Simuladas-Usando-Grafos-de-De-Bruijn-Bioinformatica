"""
Simula lecturas con tamaños reales para el Verkko2 original, a partir de una región
del cromosoma 21 humano. Uso:
    python simular_lecturas.py chr21.fa carpeta_salida
Genera hifi.fastq.gz, ont.fastq.gz, hic_R1/R2.fastq.gz y verdad.fasta (solo para evaluar).
"""
import gzip
import os
import sys

import numpy as np

INICIO, LARGO = 32_000_000, 2_000_000
HOM = (900_000, 1_150_000)          # tramo idéntico en ambos haplotipos, mayor que una lectura ONT
DUP, DUP_A = (300_000, 340_000), 1_500_000   # 40 kb repetidos: más que HiFi, menos que ONT
rng = np.random.default_rng(7)
BASES = np.frombuffer(b"ACGT", np.uint8)
COMP = np.zeros(256, np.uint8)
COMP[list(b"ACGT")] = list(b"TGCA")


def region(ruta):
    with open(ruta) as f:
        f.readline()
        s = "".join(l.strip() for l in f).upper()[INICIO:INICIO + LARGO]
    a = np.frombuffer(s.encode(), np.uint8).copy()
    if len(a) < LARGO or not np.isin(a, BASES).all():
        raise SystemExit("La región elegida es corta o contiene N.")
    a[DUP_A:DUP_A + DUP[1] - DUP[0]] = a[DUP[0]:DUP[1]]
    return a


def otras(x):
    """Una base distinta para cada posición."""
    i = np.searchsorted(BASES, x)
    return BASES[(i + rng.integers(1, 4, len(x))) % 4]


def mutar(s, tasa, indels):
    s = s.copy()
    n = len(s)
    r = rng.random(n)
    sus = r < tasa * (0.5 if indels else 1)
    s[sus] = otras(s[sus])
    if indels:
        rep = np.ones(n, int)
        rep[(r >= tasa * .5) & (r < tasa * .75)] = 0
        rep[(r >= tasa * .75) & (r < tasa)] = 2
        s = np.repeat(s, rep)
    return s


def genoma(base):
    tel = np.frombuffer(b"CCCTAA" * 900, np.uint8)
    h1 = base
    h2 = np.concatenate([mutar(base[:HOM[0]], 0.0015, True), base[HOM[0]:HOM[1]], mutar(base[HOM[1]:], 0.0015, True)])
    return [np.concatenate([tel, h, COMP[tel][::-1]]) for h in (h1, h2)]


def escribir(f, nombre, s, q):
    f.write(b"@" + nombre.encode() + b"\n" + s.tobytes() + b"\n+\n" + q * len(s) + b"\n")


def largas(haps, ruta, cob, media, desv, error, q):
    with gzip.open(ruta, "wb", 1) as f:
        n = 0
        for h in haps:
            for _ in range(int(cob * (len(h) + media) / media)):
                L = int(max(rng.normal(media, desv), media / 2))
                i = int(rng.integers(-L + 1, len(h)))
                s = h[max(i, 0):i + L]
                if len(s) < 2000:
                    continue
                if rng.random() < .5:
                    s = COMP[s][::-1]
                n += 1
                escribir(f, f"r{n}", mutar(s, error, True), q)
    print(ruta, n, "lecturas")


def hic(haps, carpeta, pares, largo=150):
    with gzip.open(f"{carpeta}/hic_R1.fastq.gz", "wb", 1) as a, gzip.open(f"{carpeta}/hic_R2.fastq.gz", "wb", 1) as b:
        for n in range(pares):
            h = haps[rng.integers(2)]
            g = haps[rng.integers(2)] if rng.random() < 0.05 else h     # ruido
            x = int(rng.integers(len(h) - largo))
            d = int(1000 * (len(h) / 1000) ** rng.random()) * (1 if rng.random() < .5 else -1)
            y = min(max(x + d, 0), len(g) - largo)
            for f, s in ((a, h[x:x + largo]), (b, g[y:y + largo])):
                if rng.random() < .5:
                    s = COMP[s][::-1]
                escribir(f, f"h{n}", mutar(s, 0.002, False), b"I")
    print("Hi-C", pares, "pares")


if __name__ == "__main__":
    fa, sal = sys.argv[1:3]
    os.makedirs(sal, exist_ok=True)
    haps = genoma(region(fa))
    with open(f"{sal}/verdad.fasta", "w") as f:
        for i, h in enumerate(haps, 1):
            f.write(f">hap{i}\n{h.tobytes().decode()}\n")
    largas(haps, f"{sal}/hifi.fastq.gz", 25, 15_000, 2_000, 0.001, b"I")
    largas(haps, f"{sal}/ont.fastq.gz", 15, 100_000, 15_000, 0.02, b"5")
    hic(haps, sal, 500_000)
