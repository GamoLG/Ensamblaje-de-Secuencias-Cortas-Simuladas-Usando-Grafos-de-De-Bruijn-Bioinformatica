"""
GENOMA COMPLETO DIPLOIDE - los cinco pasos de Verkko2 sobre cromosomas enteros.

Entrada: cromosomas reales completos (por defecto, levadura S. cerevisiae R64).
  1. Datos      se crea el segundo haplotipo y se simulan LA (HiFi), UL (ONT) y Hi-C
  2. Grafo      corrección, De Bruijn k=101 con las dos hebras, puentes con LA y con UL
  3. Faseo      homología + Hi-C + Kernighan-Lin, por componente
  4. Rutas y andamios   una ruta por haplotipo; Hi-C une sus extremos en 4 orientaciones
  5. Resultado  un FASTA por haplotipo y evaluación contra los cromosomas reales
"""
import gzip
import math
import os
import re
import time
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

from . import euler, evaluacion, motor
from .andamiaje import _cerca, rutas_haplotipo
from .faseo import kernighan_lin
from .io_fasta import CARPETA_DATOS
from .motor import KA, U, Lecturas, codificar, kmers31, letras, rc

LEVADURA = os.path.join(CARPETA_DATOS, "levadura_S_cerevisiae_R64.fasta.gz")
ROMANOS = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split()
PREDETERMINADOS = ["I", "III", "VI", "XII"]
RDNA_XII = (451575, 460712)                     # una unidad de rDNA en la referencia
ETAPAS = ["Lecturas cortas (k=21)", "LA (tipo HiFi)", "LA + UL (tipo ONT)",
          "+ Faseo con Hi-C", "+ Andamiaje con Hi-C"]
MIN_NODO = 10_000                               # nodo "grande" (200 kb en Verkko2)
VENTANA = 100_000                               # extremo de ruta (5 Mb en Verkko2)


@dataclass
class ConfigDiploide:
    semilla: int = 7
    tasa_variantes: float = 1 / 300
    largo_loh: int = 100_000                    # tramo idéntico en ambos haplotipos
    cob_la: int = 25                            # coberturas por haplotipo
    largo_la: int = 15_000
    error_la: float = 0.001
    cob_ul: int = 15
    largo_ul: int = 50_000
    error_ul: float = 0.015
    cob_hic: int = 20
    ruido_hic: float = 0.05
    k: int = 101


def leer_cromosomas(ruta=LEVADURA, elegidos=None):
    """{nombre: secuencia} de un FASTA con varios registros (.gz o no)."""
    abrir = gzip.open if ruta.endswith(".gz") else open
    d, n = {}, None
    with abrir(ruta, "rt") as f:
        for l in f:
            if l.startswith(">"):
                n = l[1:].split()[0]
                d[n] = []
            elif n is not None:
                d[n].append(l.strip().upper())
    d = {n: re.sub("[^ACGT]", "", "".join(s)) for n, s in d.items()}
    if elegidos:
        faltan = [c for c in elegidos if c not in d]
        if faltan:
            raise ValueError(f"No están en el archivo: {', '.join(faltan)}. Hay: {', '.join(d)}")
        d = {c: d[c] for c in elegidos}
    return d


# ------------------------------------------------------------ paso 1: datos
def _otra(rng, x):
    return (x + rng.integers(1, 4, len(x), dtype=np.uint8)) % 4


def _errores(rng, s, tasa, indels):
    s = s.copy()
    if tasa <= 0:
        return s
    p = np.flatnonzero(rng.random(len(s), np.float32) < tasa)
    t = rng.random(len(p)) if indels else np.zeros(len(p))
    sus = p[t < 0.5]
    s[sus] = _otra(rng, s[sus])
    if not indels:
        return s
    veces = np.ones(len(s), np.int64)
    veces[p[(t >= 0.5) & (t < 0.75)]] = 0
    veces[p[t >= 0.75]] = 2
    return np.repeat(s, veces)


def _variar(rng, s, tasa):
    """Segundo haplotipo: 90 % sustituciones y 10 % indels de 1 a 3 bases."""
    p = np.flatnonzero(rng.random(len(s)) < tasa)
    t = rng.random(len(p))
    s = s.copy()
    s[p[t < 0.9]] = _otra(rng, s[p[t < 0.9]])
    veces = np.ones(len(s), np.int64)
    for x in p[(t >= 0.9) & (t < 0.95)]:
        veces[x:x + rng.integers(1, 4)] = 0
    veces[p[t >= 0.95]] = rng.integers(2, 5, int((t >= 0.95).sum()))
    return np.repeat(s, veces)


def _telomero(rng):
    """Telómero de levadura: repeticiones irregulares C(1-3)A, distinto en cada extremo."""
    return codificar("".join("C" * n + "A" for n in rng.integers(1, 4, 110)))[:300]


def simular_genoma(cromosomas, cfg):
    rng = np.random.default_rng(cfg.semilla)
    verdad, regiones = {}, {}
    for nombre, s in cromosomas.items():
        c, L = codificar(s), len(s)
        rdna = RDNA_XII if nombre == "XII" and L > 1_000_000 else None
        loh = None
        if L > 6 * cfg.largo_loh and cfg.largo_loh:           # LOH, lejos del rDNA y de las puntas
            i = int(L * (0.70 if rdna else 0.55))
            loh = (i, i + cfg.largo_loh)
        for h in (1, 2):
            v = (lambda x: x) if h == 1 else (lambda x: _variar(rng, x, cfg.tasa_variantes))
            partes, i = [("telómero", _telomero(rng))], 0
            for tipo, zona in sorted([("rDNA", rdna), ("LOH", loh)], key=lambda t: t[1] or (0, 0)):
                if zona is None:
                    continue
                partes.append(("única", v(c[i:zona[0]])))
                x = c[zona[0]:zona[1]]
                partes.append((tipo, np.tile(x, rng.integers(14, 19)) if tipo == "rDNA" else x))
                i = zona[1] + (zona[1] - zona[0] if tipo == "rDNA" else 0)     # la referencia trae 2 copias
            partes += [("única", v(c[i:])), ("telómero", 3 - _telomero(rng)[::-1])]
            pos, reg = 0, []
            for t, x in partes:
                reg.append((t, pos, pos + len(x)))
                pos += len(x)
            verdad[f"{nombre}_h{h}"] = np.concatenate([x for _, x in partes])
            regiones[f"{nombre}_h{h}"] = reg
    return verdad, regiones


def _lecturas(rng, verdad, cob, largo, error, indels):
    out = []
    for g in verdad.values():
        m = min(largo, len(g) // 3)
        for _ in range(int(cob * (len(g) + m) / m)):
            n = int(np.clip(rng.normal(m, 0.12 * m), 0.6 * m, 1.4 * m))
            i = int(rng.integers(-n + 1, len(g)))
            s = g[max(i, 0):i + n]
            if len(s) < 500:
                continue
            if rng.random() < 0.5:                            # hebra al azar
                s = 3 - s[::-1]
            out.append(_errores(rng, s, error, indels))
    return Lecturas(out)


def _hic(rng, verdad, cfg, largo=150):
    """Pares Hi-C: contacto proporcional a 1/distancia, más ruido entre moléculas."""
    ms = list(verdad.values())
    L = np.array([len(m) for m in ms])
    n = int(cfg.cob_hic * L.sum() / (2 * largo))
    m1 = rng.choice(len(ms), n, p=L / L.sum())
    x = (rng.random(n) * (L[m1] - largo)).astype(np.int64)
    d = (500 * (L[m1] / 500) ** rng.random(n)).astype(np.int64) * rng.choice([-1, 1], n)
    m2, y = m1.copy(), x + d
    ruido = rng.random(n) < cfg.ruido_hic
    m2[ruido] = rng.choice(len(ms), int(ruido.sum()), p=L / L.sum())
    y[ruido] = (rng.random(int(ruido.sum())) * (L[m2[ruido]] - largo)).astype(np.int64)
    ok = (y >= 0) & (y + largo <= L[m2])
    ini = np.concatenate([[0], np.cumsum(L)])
    todo = np.concatenate(ms)

    def extraer(m, p):
        s = todo[(ini[m] + p)[:, None] + np.arange(largo)]
        inv = rng.random(len(s)) < 0.5
        s[inv] = 3 - s[inv][:, ::-1]
        e = rng.random(s.shape, np.float32) < 0.002
        s[e] = _otra(rng, s[e])
        return s
    return extraer(m1[ok], x[ok]), extraer(m2[ok], y[ok])


# ------------------------------------------------------- paso 3: Hi-C y faseo
def alinear_hic(lecturas, idx, paso=4):
    """Para cada lectura: hasta 5 lugares posibles (nodo, posición) y cuántos son.
    1 = ubicación única; más de 1 equivale a calidad de mapeo cero; 0 = descartada."""
    n, L = lecturas.shape
    veces, lugar = np.zeros(n, np.int64), np.full(n, -1)
    for a in range(0, n, 100_000):
        s = lecturas[a:a + 100_000]
        f, _ = kmers31(s.ravel())
        q = (np.arange(len(s))[:, None] * L + np.arange(0, L - KA + 1, paso)).ravel()
        j = idx.buscar(f[q]).reshape(len(s), -1)
        c = np.where(j >= 0, idx.veces[j], 99)
        m = c.argmin(1)
        r = np.arange(len(s))
        veces[a:a + len(s)] = np.where(c[r, m] < 99, c[r, m], 0)
        lugar[a:a + len(s)] = j[r, m]
    return veces, lugar


def homologia(g, idx, esp, grandes):
    """Pares de nodos que comparten secuencia y su clase, con las reglas del artículo."""
    rep = lambda n: min(n, esp[n])
    N = g._id + 1
    gr = np.zeros(N, bool)
    for n in grandes:
        gr[n] = gr[esp[n]] = True
    reps = np.zeros(N, np.int64)
    for n in g.sec:
        reps[n] = min(n, esp[n] or n)
    comp = Counter()
    for d in range(1, 5):
        i = np.flatnonzero(idx.km[d:] == idx.km[:-d])
        a, b = idx.nodo[i], idx.nodo[i + d]
        si = gr[a] & gr[b]
        a, b = reps[a[si]], reps[b[si]]
        cl, ct = np.unique(np.minimum(a, b) * N + np.maximum(a, b), return_counts=True)
        for x, c in zip(cl.tolist(), ct.tolist()):
            if x // N != x % N:
                comp[x // N, x % N] += c * idx.m // 2         # el grafo tiene las dos hebras
    vec = defaultdict(list)
    for (a, b), c in comp.items():
        if c >= 1000:
            vec[a].append((c, b)); vec[b].append((c, a))
    hom, repet = set(), set()
    for a, l in vec.items():
        l.sort(reverse=True)
        for j, (c, b) in enumerate(l):
            seg = l[1][0] if len(l) > 1 else 0
            # homólogos partidos en trozos: varios trozos pueden corresponder a un mismo nodo
            propio = c > min(len(g.sec[a]), len(g.sec[b])) / 3
            if propio and ((j == 0 and c > 1.5 * seg) or c > 0.6 * len(g.sec[b])):
                hom.add(frozenset((a, b)))
            elif c > max(MIN_NODO, 0.1 * min(len(g.sec[a]), len(g.sec[b]))):
                # solo repeticiones grandes: compartir un transposón no invalida los contactos
                repet.add(frozenset((a, b)))
    return hom, repet - hom


def fasear(g, esp, idx, hic, cfg):
    hap = motor.cobertura_haplotipo(g, 1000)
    rep = lambda n: min(n, esp[n])
    simple = {n for n in g.sec if esp[n] is not None and g.cob[n] < 1.5 * hap and n not in g.suc[n]}
    grandes = sorted({rep(n) for n in simple if len(g.sec[n]) >= MIN_NODO})
    hom, repet = homologia(g, idx, esp, grandes)

    (va, la), (vb, lb) = hic                                  # solo pares con ambos extremos únicos
    si = (va == 1) & (vb == 1)
    a, b = idx.nodo[la[si]], idx.nodo[lb[si]]
    N = g._id + 1
    reps = np.arange(N)
    for n in g.sec:
        if esp[n] is not None:
            reps[n] = rep(n)
    a, b = reps[a], reps[b]
    cl, ct = np.unique(np.minimum(a, b) * N + np.maximum(a, b), return_counts=True)
    contactos = {frozenset((x // N, x % N)): c for x, c in zip(cl.tolist(), ct.tolist()) if x // N != x % N}

    # componentes: aristas del grafo + aristas de homología (como en el artículo)
    padre = {rep(n) if esp[n] is not None else n: None for n in g.sec}
    padre = {n: n for n in padre}

    def raiz(x):
        while padre[x] != x:
            padre[x] = padre[padre[x]]
            x = padre[x]
        return x
    r_ = lambda n: rep(n) if esp[n] is not None else n
    for u, v in g.aristas():
        padre[raiz(r_(u))] = raiz(r_(v))
    for e in hom:
        x, y = e
        padre[raiz(x)] = raiz(y)
    comps = defaultdict(list)
    for n in grandes:
        comps[raiz(n)].append(n)
    fase, pesos, dudosos = {}, {}, 0
    for ns in comps.values():
        cj = set(ns)
        peso = {e: c for e, c in contactos.items() if e <= cj and e not in repet}
        pmax = max(peso.values(), default=1)
        for e in hom:
            if e <= cj:
                peso[e] = -10 * pmax
        A, B = kernighan_lin(ns, peso, 60, cfg.semilla)[0] if len(ns) > 1 else (set(ns), set())
        pesos.update(peso)
        # apoyo: contactos dentro de los grupos frente a los que hubo que cortar
        dentro = sum(w for e, w in peso.items() if w > 0 and (e <= A or e <= B))
        corte = sum(w for e, w in peso.items() if w > 0 and not (e <= A or e <= B))
        dudosos += len(ns) > 2 and dentro < 2 * max(corte, 1)
        for x in ns:
            fase[x] = 1 if x in A else 2
    # nodos cortos: mayoría clara de contactos, 2.5 a 1
    votos = defaultdict(Counter)
    for e, c in contactos.items():
        x, y = e
        for p, q in ((x, y), (y, x)):
            if p not in fase and p in simple and q in fase and raiz(p) == raiz(q):
                votos[p][fase[q]] += c
    cortos = {}
    for n, c in votos.items():
        (h, x), *resto = c.most_common(2)
        if x >= 3 and x >= 2.5 * (resto[0][1] if resto else 0):
            cortos[n] = h
    fase.update(cortos)
    doble = {}
    for n, h in fase.items():
        doble[n] = doble[esp[n]] = h
    return dict(fase=doble, grandes=grandes, homologos=hom, repeticion=repet, contactos=contactos, peso=pesos,
                componente={n: raiz(r_(n)) for n in g.sec}, n_componentes=len(comps), dudosos=dudosos, cobertura=hap)


# ------------------------------------------------------- paso 4: rutas y andamios
def extraer_rutas(g, esp, fase):
    """Rutas por haplotipo, una por molécula (se descarta la copia de la hebra contraria)."""
    rutas, vistas = [], set()
    for h, cam in rutas_haplotipo(g, fase):
        # un nodo sin haplotipo pegado a un nudo puede ser otra copia de la repetición: se
        # recorta y queda dentro del hueco. Si no continúa, es la punta del cromosoma y se deja.
        while cam[-1] not in fase and g.suc[cam[-1]]:
            cam = cam[:-1]
        while cam[0] not in fase and g.pre[cam[0]]:
            cam = cam[1:]
        inv = tuple(esp[n] for n in reversed(cam))
        propios = [n for n in cam if n in fase]
        if any(n in vistas for n in propios):
            continue
        vistas.update(propios)
        vistas.update(esp[n] for n in propios)
        if len(g.secuencia(cam)) >= 1000:                     # menos que eso es un resto del nudo
            rutas.append((h, cam, list(inv)))
    return rutas


def es_telomero(s):
    """(inicio, fin): C1-3A al comienzo y TG1-3 al final (o CCCTAA/TTAGGG)."""
    a, b = s[:120], s[-120:]
    pa = a.count("C") + a.count("A") >= 114 and a.count("CA") + a.count("CCCTAA") >= 12
    pb = b.count("G") + b.count("T") >= 114 and b.count("TG") + b.count("TTAGGG") >= 12
    return len(s) >= 120 and pa, len(s) >= 120 and pb


def andamiar(g, esp, idx, rutas, f, hic, razon=1.5, min_enlaces=8):
    """Une EXTREMOS de rutas: (ruta, 'I') es el inicio y (ruta, 'F') el final. Unir F-I, F-F,
    I-I o I-F equivale a las cuatro orientaciones que evalúa Verkko2."""
    secs = [g.secuencia(c) for _, c, _ in rutas]
    tel = [es_telomero(s) for s in secs]
    L = [len(s) for s in secs]
    donde = defaultdict(list)                                 # nodo -> (ruta, desplazamiento)
    for i, (_, cam, inv) in enumerate(rutas):
        p = 0
        for n in cam:
            donde[n].append((i, p, 1))
            donde[esp[n]].append((i, p + len(g.sec[n]) - 1, -1))
            p += len(g.sec[n]) - g.k + 1

    def extremos(j, v):
        out = set()
        for x in range(j, j + v):
            for i, o, s in donde.get(int(idx.nodo[x]), ()):
                q, w = o + s * int(idx.pos[x]), min(VENTANA, L[i] / 2)
                if q <= w:
                    out.add((i, "I"))
                if q >= L[i] - w:
                    out.add((i, "F"))
        return out
    libre = lambda e: not tel[e[0]][0 if e[1] == "I" else 1]
    # solo interesan lecturas que caen en nodos de alguna ruta con un extremo sin telómero
    util = np.zeros(g._id + 1, bool)
    for n, l in donde.items():
        util[n] = any(libre((i, x)) for i, _, _ in l for x in "IF")
    (va, la), (vb, lb) = hic
    prim, secu = Counter(), Counter()
    idx_ok = lambda v, l: (v > 0) & util[idx.nodo[np.maximum(l, 0)]]
    for k in np.flatnonzero(idx_ok(va, la) & idx_ok(vb, lb)).tolist():
        ea, eb = extremos(la[k], va[k]), extremos(lb[k], vb[k])
        w = 1 / (int(va[k]) * int(vb[k]))                     # multimapeo: 1 / alineamientos
        for x in ea:
            for y in eb:
                if x[0] == y[0] or not libre(x) or not libre(y):
                    continue
                if f["componente"][rutas[x[0]][1][0]] == f["componente"][rutas[y[0]][1][0]] \
                        and rutas[x[0]][0] != rutas[y[0]][0]:
                    continue                                  # mismo componente, otro haplotipo
                e = tuple(sorted((x, y)))
                prim[e] += w
                if va[k] == vb[k] == 1:
                    secu[e] += 1

    sale = lambda e: rutas[e[0]][1][-1] if e[1] == "F" else rutas[e[0]][2][-1]
    entra = lambda e: rutas[e[0]][1][0] if e[1] == "I" else rutas[e[0]][2][0]

    # dónde cae cada extremo libre sobre las demás rutas (para la bonificación x5)
    sobre = {}
    for e in {x for p in prim for x in p}:
        s = secs[e[0]][:20_000] if e[1] == "I" else secs[e[0]][-20_000:]
        ff, rr = kmers31(codificar(s))
        j = idx.buscar(ff[:len(s) - KA + 1])
        pos = defaultdict(list)
        for x in j[j >= 0].tolist():
            for y in range(x, x + int(idx.veces[x])):
                for i, o, sg in donde.get(int(idx.nodo[y]), ()):
                    if i != e[0]:
                        pos[i].append(o + sg * int(idx.pos[y]))
        sobre[e] = {i: float(np.median(p)) for i, p in pos.items() if len(p) * idx.m > 5000}
    # ruido de fondo: contactos únicos entre componentes distintos, por par de bases posible.
    # Una unión real debe superarlo con holgura; si no, se uniría cualquier par de puntas.
    tam_c, cruces = Counter(), 0
    for i, (_, cam, _) in enumerate(rutas):
        tam_c[f["componente"][cam[0]]] += L[i]
    nc = np.zeros(g._id + 1, np.int64)
    for n, c in f["componente"].items():
        nc[n] = c
    si = (va == 1) & (vb == 1)
    cruces = int((nc[idx.nodo[la[si]]] != nc[idx.nodo[lb[si]]]).sum())
    todo = sum(L)
    area = (todo ** 2 - sum(x * x for x in tam_c.values())) / 2
    v_ = lambda e: min(VENTANA, L[e[0]] / 2)
    for e in list(prim):
        esperado = cruces / area * v_(e[0]) * v_(e[1]) if area > 0 else 0
        if secu[e] < max(3, 5 * esperado):
            del prim[e]
            secu.pop(e, None)
    boni = {}
    for x, y in prim:
        b = 1
        if _cerca(g, sale(x), entra(y), 6):
            b *= 3                                            # cerca en el grafo
        if any(abs(sobre[x][t] - sobre[y][t]) < 200_000 for t in sobre[x].keys() & sobre[y].keys()):
            b *= 5                                            # homólogos contiguos de una tercera ruta
        boni[x, y] = b
    for t in (prim, secu):
        for e in t:
            t[e] *= boni[e]

    pareja = {}

    def cadena(e):
        """Otro extremo del andamio al que pertenece e."""
        while True:
            e = (e[0], "F" if e[1] == "I" else "I")
            if e not in pareja:
                return e
            e = pareja[e]

    def buscar(tabla):
        hubo = False
        for (x, y), w in sorted(tabla.items(), key=lambda t: (-t[1], t[0])):
            if x in pareja or y in pareja or w < min_enlaces or cadena(x) == y:
                continue
            rival = max((z for (a, b), z in tabla.items() if (a, b) != (x, y) and {a, b} & {x, y}
                         and a not in pareja and b not in pareja), default=0)
            if w > razon * rival:
                pareja[x], pareja[y] = y, x
                hubo = True
        return hubo
    while buscar(prim) or buscar(secu):
        pass

    # tamaño medio de los huecos: copias del nudo repetido según su cobertura
    hap, n_u = f["cobertura"], len(pareja) // 2
    nudo = sum((len(g.sec[n]) - g.k + 1) * g.cob[n] / hap for n in g.sec if g.cob[n] > 8 * hap) / 2
    hueco = int(nudo / n_u) if n_u and nudo > 1000 else 1000
    andamios, usadas = [], set()
    for i in range(len(rutas)):
        if i in usadas:
            continue
        ini = cadena((i, "F"))                                # empieza por una punta del andamio
        partes, e = [], ini
        while True:
            r = e[0]
            usadas.add(r)
            partes.append((r, 1 if e[1] == "I" else -1))
            fin = (r, "F" if e[1] == "I" else "I")
            if fin not in pareja:
                break
            e = pareja[fin]
        andamios.append(dict(hap=rutas[i][0], partes=partes, sec=("N" * hueco).join(
            secs[r] if o > 0 else rc(secs[r]) for r, o in partes)))
    andamios.sort(key=lambda a: -len(a["sec"]))
    return dict(andamios=andamios, contigs=secs, hueco=hueco, enlaces=dict(prim), bonos=boni,
                uniones=[(x, y) for x, y in pareja.items() if x < y])


# ----------------------------------------------------------- paso 5: evaluación
class Verdad:
    """K-mers canónicos del genoma real y a qué molécula pertenece cada marcador."""

    def __init__(self, verdad):
        self.nombres = list(verdad)
        self.sec = {n: letras(c) for n, c in verdad.items()}
        self.total = sum(map(len, verdad.values()))
        km = [self._k(c) for c in verdad.values()]
        mol = np.concatenate([np.full(len(k), i, np.int16) for i, k in enumerate(km)])
        km = np.concatenate(km)
        o = np.argsort(km, kind="stable")
        km, mol = km[o], mol[o]
        c = np.flatnonzero(np.concatenate([[True], km[1:] != km[:-1]]))
        self.km = km[c]
        lo, hi = np.minimum.reduceat(mol, c), np.maximum.reduceat(mol, c)
        self.dueno = np.where(lo == hi, lo, -1)               # -1: compartido, no distingue
        self.extremos = {n: (s[:100], s[-100:]) for n, s in self.sec.items()}

    @staticmethod
    def _k(c):
        f, r = kmers31(c)
        return np.minimum(f, r)[:max(len(c) - KA + 1, 0)]

    def evaluar(self, secs):
        vistos = np.zeros(len(self.km), bool)
        err = tot = malos = marcas = cambios = mezclas = t2t = sinh = exactas = 0
        det = []
        for s in secs:
            trozos = [t for t in re.split("N+", s) if len(t) >= KA]
            m = []
            for t in trozos:
                k = self._k(codificar(t))
                i = np.minimum(np.searchsorted(self.km, k), len(self.km) - 1)
                ok = self.km[i] == k
                vistos[i[ok]] = True
                err += int((~ok).sum()); tot += len(k)
                d = self.dueno[i[ok]]
                m.append(d[d >= 0])
            m = np.concatenate(m) if m else np.zeros(0, int)
            c = np.bincount(m, minlength=len(self.nombres))
            du = int(c.argmax()) if len(m) else None
            cr = Counter()
            for i, x in enumerate(c.tolist()):
                cr[self.nombres[i].rsplit("_h", 1)[0]] += x
            mez = len(m) > 0 and sum(cr.values()) - max(cr.values()) > 0.02 * len(m)
            a, b = es_telomero(s)
            nom = self.nombres[du] if du is not None else None
            pur = c[du] / len(m) if len(m) else None
            ex = nom is not None and all(t in self.sec[nom] or rc(t) in self.sec[nom] for t in trozos)
            pr, ul = s[:100], s[-100:]
            compl = nom is not None and not mez and pur >= 0.99 and \
                ((pr, ul) == self.extremos[nom] or (rc(ul), rc(pr)) == self.extremos[nom])
            t2t += bool(a and b); sinh += bool(a and b and "N" not in s)
            exactas += ex; mezclas += bool(mez)
            malos += len(m) - (int(c[du]) if du is not None else 0); marcas += len(m)
            cambios += int((m[1:] != m[:-1]).sum())
            det.append(dict(largo=len(s), origen=nom, pureza=pur, t2t=bool(a and b), huecos="N" in s,
                            exacto=ex, completo=compl))
        p = 1 - (1 - err / tot) ** (1 / KA) if tot else 1
        ls = [len(s) for s in secs]
        return dict(piezas=len(secs), n50=evaluacion.ng50(ls, sum(ls)), ng50=evaluacion.ng50(ls, self.total),
                    mayor=max(ls, default=0), t2t=t2t, t2t_sin_huecos=sinh, moleculas=len(self.nombres),
                    completos=len({d["origen"] for d in det if d["completo"]}), exactos=exactas,
                    qv=math.inf if p <= 0 else -10 * math.log10(p), completitud=100 * vistos.mean(),
                    hamming=100 * malos / marcas if marcas else 0.0, cambios=cambios, mezclas=mezclas, detalle=det)


def mapa_contactos(g, esp, idx, rutas, a, hic, casillas=240):
    """Matriz de contactos Hi-C sobre los andamios finales (la figura clásica de Hi-C)."""
    ini, p, total = {}, 0, sum(len(x["sec"]) for x in a["andamios"])
    limites = [0]
    for x in a["andamios"]:
        for r_, o in x["partes"]:
            ini[r_] = (p, o)
            p += len(a["contigs"][r_]) + a["hueco"]
        p -= a["hueco"]
        limites.append(p)
    N = g._id + 1
    base, signo = np.full(N, -1.0), np.ones(N)
    veces = Counter(min(n, esp[n]) for _, cam, _ in rutas for n in cam)
    for i, (_, cam, _) in enumerate(rutas):
        q, L = 0, len(a["contigs"][i])
        b, o = ini[i]
        for n in cam:
            ln = len(g.sec[n])
            if veces[min(n, esp[n])] == 1:                                 # los compartidos no dicen haplotipo
                base[n], signo[n] = (b + q, 1) if o > 0 else (b + L - 1 - q, -1)
                base[esp[n]], signo[esp[n]] = (b + q + ln - 1, -1) if o > 0 else (b + L - q - ln, 1)
            q += ln - g.k + 1
    (va, la), (vb, lb) = hic
    si = (va == 1) & (vb == 1)
    x, y = (idx.nodo[l[si]] for l in (la, lb))
    px, py = (base[n] + signo[n] * idx.pos[l[si]] for n, l in ((x, la), (y, lb)))
    ok = (base[x] >= 0) & (base[y] >= 0)
    i, j = (np.minimum((q[ok] / total * casillas).astype(int), casillas - 1) for q in (px, py))
    m = np.zeros((casillas, casillas), int)
    np.add.at(m, (i, j), 1)
    return dict(matriz=(m + m.T).tolist(), limites=limites, total=total)


def _una_hebra(g):
    esp = motor.espejos(g)
    return [s for n, s in g.sec.items() if esp[n] is None or n <= esp[n]]


# ------------------------------------------------------------------- todo junto
def ejecutar(cromosomas, cfg=None, avisar=lambda t: None):
    cfg = cfg or ConfigDiploide()
    corto = [n for n, s in cromosomas.items() if len(s) < 50_000]
    if corto:
        raise ValueError(f"Cada cromosoma debe medir al menos 50,000 nt. Muy cortos: {', '.join(corto)}")
    t0, r = time.time(), dict(cfg=cfg, metricas={})

    def nota(t):
        avisar(f"[{time.time() - t0:5.0f} s] {t}")
    rng = np.random.default_rng(cfg.semilla + 1)

    verdad, r["regiones"] = simular_genoma(cromosomas, cfg)
    nota(f"Paso 1. Genoma diploide: {len(cromosomas)} cromosomas x 2 haplotipos = "
         f"{sum(map(len, verdad.values())):,} nt")
    la = _lecturas(rng, verdad, cfg.cob_la, cfg.largo_la, cfg.error_la, False)
    ul = _lecturas(rng, verdad, cfg.cob_ul, cfg.largo_ul, cfg.error_ul, True)
    h1, h2 = _hic(rng, verdad, cfg)
    nota(f"   {len(la):,} lecturas LA, {len(ul):,} UL y {len(h1):,} pares Hi-C, de ambas hebras")
    v = r["verdad"] = Verdad(verdad)

    def medir(i, secs):
        m = r["metricas"][ETAPAS[i]] = v.evaluar(secs)
        return f"{m['piezas']:,} piezas, N50 {m['n50']:,}"
    g = motor.construir(Lecturas(list(verdad.values())), euler.K, 1)
    nota(f"Referencia: con k=21 y sin errores quedarían {medir(0, _una_hebra(g))}")

    n = motor.corregir(la)
    nota(f"Paso 2. {n:,} bases corregidas en las lecturas LA")
    g = motor.construir(la, cfg.k)
    b, p = g.quitar_burbujas(), g.quitar_puntas(4 * cfg.k)
    nota(f"   Grafo con k={cfg.k}: {len(g.sec) // 2:,} nodos ({(b + p) // 2} errores eliminados)")
    mapa = motor.preparar_mapa(g)                             # grafo inicial: guía para las UL
    n, e = motor.puentear(g, la, True, 150)
    n2, e2 = motor.puentear(g, la, True, 500)
    n += motor.puentear(g, la, True, 2000, copias=2)[0] + motor.puentear_frontera(g, la, None, True)
    nota(f"   Puentes con LA: {n + n2:,}, y {e + e2} extremos de cromosoma. {medir(1, _una_hebra(g))}")
    n, e = motor.puentear(g, ul, False, 500, mapa)
    n += motor.puentear(g, ul, False, 2000, mapa, copias=2)[0]
    n += motor.puentear_frontera(g, ul, mapa, False)
    n2, e2 = motor.puentear(g, ul, False, 500, mapa)
    nota(f"   Puentes con UL: {n + n2:,}, y {e + e2} extremos. {medir(2, _una_hebra(g))}")

    del mapa, la, ul
    esp = motor.espejos(g)
    idx = motor.Indice(g, 1, 5)
    hic = alinear_hic(h1, idx), alinear_hic(h2, idx)
    f = fasear(g, esp, idx, hic, cfg)
    unicos = int(((hic[0][0] == 1) & (hic[1][0] == 1)).sum())
    nota(f"Paso 3. Hi-C: {unicos:,} pares únicos. {len(f['grandes'])} nodos grandes, {len(f['homologos'])} pares "
         f"homólogos, {f['n_componentes']} componentes faseados con Kernighan-Lin")
    if f["dudosos"]:
        nota(f"   AVISO: {f['dudosos']} componente(s) con poco apoyo de Hi-C; su faseo puede estar mal")
    rutas = extraer_rutas(g, esp, f["fase"])
    a = andamiar(g, esp, idx, rutas, f, hic)
    nota(f"   Rutas por haplotipo: {medir(3, a['contigs'])}")
    x = medir(4, [s["sec"] for s in a["andamios"]])
    nota(f"Paso 4. {len(a['uniones'])} uniones con Hi-C. {x}")
    m = r["metricas"][ETAPAS[4]]
    r["mapa"] = mapa_contactos(g, esp, idx, rutas, a, hic)
    r["antes"] = _una_hebra(g)                                # piezas antes de usar Hi-C, para dibujar
    r.update(g=g, esp=esp, faseo=f, rutas=rutas, andamiaje=a, segundos=time.time() - t0)
    r["final"] = []
    for i, (s, d) in enumerate(zip(a["andamios"], m["detalle"]), 1):
        r["final"].append((f"andamio{i}_haplotipo{s['hap']}_{'T2T' if d['t2t'] else 'parcial'}", s["sec"]))
    nota(f"Paso 5. {m['completos']} de {m['moleculas']} cromosomas completos de telómero a telómero")
    return r


def tabla(r):
    fmt = "{:<24}{:>7}{:>11}{:>9}{:>11}{:>9}{:>8}{:>10}{:>9}"
    out = [fmt.format("Etapa", "Piezas", "N50", "T2T", "Completos", "QV", "Compl%", "Hamming%", "Mezclas")]
    for e, m in r["metricas"].items():
        out.append(fmt.format(e, f"{m['piezas']:,}", f"{m['n50']:,}", f"{m['t2t']}/{m['moleculas']}",
                              f"{m['completos']}/{m['moleculas']}", "sin err" if m["qv"] == math.inf else f"{m['qv']:.1f}",
                              f"{m['completitud']:.2f}", f"{m['hamming']:.3f}", m["mezclas"]))
    out.append("\nAndamios finales:")
    for (n, s), d in zip(r["final"], r["metricas"][ETAPAS[4]]["detalle"]):
        out.append(f"  {n:<32}{len(s):>11,} nt  origen real {str(d['origen']):<8} "
                   f"{'completo' if d['completo'] else 'incompleto'}, "
                   f"{'con hueco' if d['huecos'] else 'sin huecos'}, "
                   f"{'exacto base a base' if d['exacto'] else 'con diferencias'}")
    return "\n".join(out)
