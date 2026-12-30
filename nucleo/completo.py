"""
PARTE 2B - Genoma completo: ensambla la secuencia cargada ENTERA (virus o bacteria).

Usa los mismos pasos que Mini-Verkko2 hasta las lecturas ultralargas:
corrección -> grafo de De Bruijn -> puentes con LA -> puentes con UL.
Las repeticiones de una bacteria real son más variadas que las del genoma en miniatura;
por eso aquí se tienden puentes entre nodos únicos en vez de duplicar nodo por nodo.
No hay faseo ni andamiaje: un virus o una bacteria tiene una sola copia de su genoma.
Las lecturas son simuladas a partir de la secuencia real, con longitudes realistas.
"""
import math
import random
import time
from dataclasses import dataclass

from . import euler, evaluacion, grafo

ETAPAS = ["Lecturas cortas (k=21)", "LA (largas y precisas)", "LA + UL (ultralargas)"]
MIN_COMPLETO, MAX_COMPLETO = 5_000, 6_000_000


@dataclass
class ConfigCompleto:
    semilla: int = 7
    circular: bool = True             # la mayoría de bacterias; False para genomas lineales
    cob_la: int = 25
    largo_la: int = 10_000            # tipo HiFi
    error_la: float = 0.001
    cob_ul: int = 15
    largo_ul: int = 50_000            # tipo ONT ultralarga
    error_ul: float = 0.015
    k: int = 101


def _con_errores(rng, s, tasa, indels):
    """Salta de error en error (distancia geométrica) para no recorrer base por base."""
    out, i, base = [], 0, math.log(1 - tasa)
    while True:
        j = i + int(math.log(1 - rng.random()) / base)
        if j >= len(s):
            out.append(s[i:])
            return "".join(out)
        out.append(s[i:j])
        t = rng.random()
        if not indels or t < 0.5:
            out.append(rng.choice([b for b in "ACGT" if b != s[j]]))
        elif t < 0.75:
            out.append(s[j] + rng.choice("ACGT"))
        i = j + 1


def simular_lecturas(rng, gen, cob, largo, error, indels, circular):
    largo = min(largo, len(gen) // 3)
    doble, L = (gen + gen[:2 * largo] if circular else gen), len(gen)
    lect = []
    for _ in range(int(cob * L / largo) + (0 if circular else cob)):
        n = int(min(max(rng.gauss(largo, largo * 0.12), largo * 0.6), largo * 1.4))
        i = rng.randrange(L) if circular else rng.randint(-n + 1, L - 1)
        r = doble[max(i, 0):i + n]
        if len(r) >= 200:
            lect.append(_con_errores(rng, r, error, indels))
    return lect


def piezas(g):
    """Contigs finales. A un contig circular se le quita el solape de cierre."""
    out = []
    for n, s in g.sec.items():
        circ = g.suc[n] == {n} and g.pre[n] == {n}
        out.append((s[:-(g.k - 1)] if circ else s, circ))
    return sorted(out, key=lambda x: -len(x[0]))


def comparar(contigs, gen, circular):
    """Qué parte del genoma real queda cubierta por contigs exactos, base a base."""
    ref = gen + gen if circular else gen
    tramos, detalle = [], []
    for s, circ in contigs:
        p = ref.find(s)
        detalle.append(dict(largo=len(s), circular=circ, exacto=p >= 0, pos=p % len(gen) if p >= 0 else None))
        if p >= 0:
            a = p % len(gen)
            tramos += [(a, min(a + len(s), len(gen))), (0, max(0, a + len(s) - len(gen)))]
    cubierto = fin = 0
    for a, b in sorted(tramos):
        if b > fin:
            cubierto += b - max(a, fin)
            fin = b
    largos = [len(s) for s, _ in contigs]
    return dict(piezas=len(contigs), n50=evaluacion.ng50(largos, sum(largos)), mayor=max(largos, default=0),
                exactos=sum(d["exacto"] for d in detalle), cubierto=100 * cubierto / len(gen), detalle=detalle)


def ejecutar(gen, cfg=None, avisar=lambda t: None, nombre=""):
    cfg = cfg or ConfigCompleto()
    if not MIN_COMPLETO <= len(gen) <= MAX_COMPLETO:
        raise ValueError(f"El modo completo acepta de {MIN_COMPLETO:,} a {MAX_COMPLETO:,} nt; "
                         f"esta secuencia tiene {len(gen):,}. Un genoma mayor necesita el Verkko2 original.")
    t0, rng, m = time.time(), random.Random(cfg.semilla), {}
    avisar(f"Genoma completo: {nombre} {len(gen):,} nt, {'circular' if cfg.circular else 'lineal'}")

    g = grafo.construir(euler.simular_lecturas(gen), euler.K, minimo=1)
    m[ETAPAS[0]] = comparar(piezas(g), gen, cfg.circular)
    avisar(f"Línea base con lecturas de 30 nt: {m[ETAPAS[0]]['piezas']:,} fragmentos")
    del g

    avisar("Paso 1. Simulando lecturas del genoma entero...")
    la = simular_lecturas(rng, gen, cfg.cob_la, cfg.largo_la, cfg.error_la, False, cfg.circular)
    ul = simular_lecturas(rng, gen, cfg.cob_ul, cfg.largo_ul, cfg.error_ul, True, cfg.circular)
    avisar(f"   {len(la):,} lecturas LA y {len(ul):,} UL")

    avisar("Paso 2. Corrigiendo lecturas LA (es lo que más tarda)...")
    la, n = grafo.corregir_lecturas(la)
    avisar(f"   {n:,} bases corregidas. Construyendo el grafo con k={cfg.k}...")
    g = grafo.construir(la, cfg.k)
    burbujas, puntas = g.quitar_burbujas(), g.quitar_puntas(4 * cfg.k)
    g.compactar()
    avisar(f"   {len(g.sec):,} nodos ({burbujas} burbujas y {puntas} puntas de error eliminadas)")

    n = grafo.puentear(g, la, exactas=True)
    m[ETAPAS[1]] = comparar(piezas(g), gen, cfg.circular)
    avisar(f"Paso 3. Lecturas LA: {n} puentes sobre repeticiones, quedan {len(g.sec):,} nodos")
    n = grafo.puentear(g, ul, exactas=False)
    contigs = piezas(g)
    m[ETAPAS[2]] = comparar(contigs, gen, cfg.circular)
    avisar(f"Paso 4. Lecturas UL: {n} puentes sobre repeticiones, quedan {len(g.sec):,} nodos")
    seg = time.time() - t0
    avisar(f"Terminado en {seg:.0f} s")
    return dict(cfg=cfg, genoma=gen, nombre=nombre, metricas=m, contigs=contigs, segundos=seg,
                final=[(f"contig{i}_{'circular' if c else 'lineal'}_{len(s)}nt", s)
                       for i, (s, c) in enumerate(contigs, 1)])


def tabla(r):
    fmt = "{:<24}{:>9}{:>12}{:>12}{:>10}{:>12}"
    out = [fmt.format("Etapa", "Piezas", "N50", "Mayor", "Exactas", "Cubierto %")]
    for e, m in r["metricas"].items():
        out.append(fmt.format(e, f"{m['piezas']:,}", f"{m['n50']:,}", f"{m['mayor']:,}", f"{m['exactos']:,}",
                              f"{m['cubierto']:.2f}"))
    d = r["metricas"][ETAPAS[2]]["detalle"]
    if len(d) == 1 and d[0]["exacto"] and d[0]["largo"] == len(r["genoma"]):
        out.append(f"\nGenoma COMPLETO en una sola pieza: {d[0]['largo']:,} nt, idéntica al original base a base.")
    else:
        out.append(f"\nNo quedó en una sola pieza: {len(d)} contigs para un genoma de {len(r['genoma']):,} nt.")
    return "\n".join(out)
