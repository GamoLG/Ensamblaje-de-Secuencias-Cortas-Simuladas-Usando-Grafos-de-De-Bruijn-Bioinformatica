"""PARTE 2 - Mini-Verkko2: encadena los cinco pasos y evalúa cada etapa."""
import time

from . import andamiaje, euler, evaluacion, faseo, grafo
from .simulador import Config, simular

ETAPAS = ["Lecturas cortas (k=21)", "LA (largas y precisas)", "LA + UL (ultralargas)",
          "+ Faseo con Hi-C", "+ Andamiaje con Hi-C"]


def ejecutar(base, cfg=None, avisar=lambda t: None):
    cfg = cfg or Config()
    t0 = time.time()
    r = dict(cfg=cfg, metricas={}, notas=[])

    def nota(t):
        r["notas"].append(t)
        avisar(t)

    nota("Paso 1. Simulando genoma diploide y lecturas...")
    d = r["datos"] = simular(base, cfg)
    v = evaluacion.Verdad(d.verdad)
    medir = lambda i, secs: r["metricas"].__setitem__(ETAPAS[i], evaluacion.evaluar(secs, v))
    nota(f"   {len(d.la):,} lecturas LA, {len(d.ul):,} UL y {len(d.hic):,} pares Hi-C de un genoma "
         f"de {v.total:,} nt ({v.n} cromosomas)")

    # línea base: el método de la Parte 1 aplicado al mismo genoma, sin errores
    cortas = [x for s in d.verdad.values() for x in euler.simular_lecturas(s)]
    r["g0"] = grafo.construir(cortas, euler.K, minimo=1)
    medir(0, list(r["g0"].sec.values()))
    _, _, msj = euler.analizar_balance((km[:-1], km[1:]) for km in euler.extraer_kmers(cortas))
    nota(f"Línea base con lecturas de 30 nt: {len(r['g0'].sec):,} fragmentos. {msj}")

    nota("Paso 2. Corrigiendo lecturas LA y construyendo el grafo...")
    la, n = grafo.corregir_lecturas(d.la)
    g = grafo.construir(la, cfg.k)
    burbujas = g.quitar_burbujas()
    puntas = g.quitar_puntas(4 * cfg.k)
    nota(f"   {n:,} bases corregidas, {puntas} puntas y {burbujas} burbujas de error eliminadas, {len(g.sec)} nodos con k={cfg.k}")
    r["g_ini"] = g.copia()
    n = grafo.desenredar(g, la, paso=5)
    r["g_la"] = g.copia()
    medir(1, list(g.sec.values()))
    nota(f"   Multiplexado con LA: {n} nodos resueltos, quedan {len(g.sec)}")
    n = grafo.desenredar(g, d.ul, paso=2)
    r["g_ul"] = g
    medir(2, list(g.sec.values()))
    nota(f"   Multiplexado con UL: {n} nodos resueltos, quedan {len(g.sec)}")

    nota("Paso 3. Faseando haplotipos con Hi-C y Kernighan-Lin...")
    al = faseo.alinear_hic(g, d.hic)
    f = r["faseo"] = faseo.fasear(g, al, cfg.semilla)
    nota(f"   {len(f['grandes'])} nodos grandes, {len(f['homologos'])} pares homólogos")

    nota("Paso 4. Extrayendo rutas y uniéndolas en andamios...")
    r["rutas"] = andamiaje.rutas_haplotipo(g, f["fase"])
    a = r["andamiaje"] = andamiaje.andamiar(g, r["rutas"], al)
    medir(3, a["contigs"])
    medir(4, [x["sec"] for x in a["andamios"]])
    m = r["metricas"][ETAPAS[4]]
    nota(f"   {len(a['contigs'])} rutas -> {len(a['andamios'])} andamios (hueco estimado: {a['hueco']:,} nt)")

    # paso 5: nombre final de cada andamio
    r["final"] = [(f"andamio{i}_hap{x['hap']}_{'T2T' if dt['t2t'] else 'parcial'}", x["sec"])
                  for i, (x, dt) in enumerate(zip(a["andamios"], m["detalle"]), 1)]
    r["segundos"] = time.time() - t0
    nota(f"Paso 5. {m['t2t']} de {v.n} cromosomas de telómero a telómero en {r['segundos']:.0f} s")
    return r


def tabla(r):
    """Tabla de métricas en texto."""
    fmt = "{:<24}{:>8}{:>9}{:>6}{:>8}{:>9}{:>10}{:>9}"
    out = [fmt.format("Etapa", "Piezas", "N50", "T2T", "QV", "Compl.%", "Hamming%", "Mezclas")]
    for e, m in r["metricas"].items():
        qv = "sin err" if m["qv"] == float("inf") else f"{m['qv']:.1f}"
        out.append(fmt.format(e, m["piezas"], f"{m['n50']:,}", f"{m['t2t']}/{m['moleculas']}", qv,
                              f"{m['completitud']:.1f}", f"{m['hamming']:.2f}", m["mezclas"]))
    return "\n".join(out)
