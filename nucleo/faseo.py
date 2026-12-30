"""
PASO 3 de Verkko2 - Faseo de haplotipos con Hi-C.

MatchGraph: qué nodos son homólogos (la "misma" región en el otro haplotipo).
HiCGraph:   cuántos contactos Hi-C hay entre cada par de nodos.
Se penalizan los enlaces entre homólogos (-10 x peso máximo), se descartan los
que se parecen solo por una repetición y se corta el grafo en dos grupos con
Kernighan-Lin, partiendo de muchas particiones al azar.
"""
import random
from collections import Counter, defaultdict

from .grafo import K_ANCLA, cobertura_haploide

MIN_NODO = 1000          # en Verkko2 son 200 kb; aquí todo está a escala


# ------------------------------------------------------- alineamiento de Hi-C
def indice_posiciones(g, k=K_ANCLA, maximo=5):
    """k-mer -> [(nodo, posición)]. Más de 5 lugares se descarta por repetitivo."""
    idx = defaultdict(list)
    for n, s in g.sec.items():
        for i in range(len(s) - k + 1):
            lugares = idx[s[i:i + k]]
            if len(lugares) <= maximo:
                lugares.append((n, i))
    return {km: l for km, l in idx.items() if len(l) <= maximo}


def ubicar(idx, r, k=K_ANCLA, paso=3):
    """Devuelve (lugares, es_unica). Una lectura es única si algún k-mer suyo
    está en un solo lugar del grafo; las demás equivalen a calidad de mapeo 0."""
    votos, donde, multiples = Counter(), {}, None
    for i in range(0, len(r) - k + 1, paso):
        l = idx.get(r[i:i + k])
        if not l:
            continue
        if len(l) == 1:
            votos[l[0][0]] += 1
            donde[l[0][0]] = l[0][1]
        elif multiples is None or len(l) < len(multiples):
            multiples = l
    if votos:
        n = votos.most_common(1)[0][0]
        return [(n, donde[n])], True
    return multiples or [], False


def alinear_hic(g, pares):
    """[(lugares1, lugares2, ambos_unicos)] solo de pares con los dos extremos ubicados."""
    idx, out = indice_posiciones(g), []
    for a, b in pares:
        la, ua = ubicar(idx, a)
        lb, ub = ubicar(idx, b)
        if la and lb:
            out.append((la, lb, ua and ub))
    return out


# ------------------------------------------------------------------ homología
def grafo_homologia(g, nodos, k=K_ANCLA):
    """Compara nodos por k-mers compartidos (en el artículo lo hace MashMap3).
    Regla del artículo: homólogo si supera 1.5 veces a la segunda opción y cubre
    más de 1/3 de alguno de los dos nodos; el resto se trata como repetición."""
    km = {n: {g.sec[n][i:i + k] for i in range(len(g.sec[n]) - k + 1)} for n in nodos}
    comp = defaultdict(dict)
    for i, a in enumerate(nodos):
        for b in nodos[i + 1:]:
            c = len(km[a] & km[b])
            if c >= 200:
                comp[a][b] = comp[b][a] = c
    homologos, repeticion = set(), set()
    for a in nodos:
        op = sorted(((c, b) for b, c in comp[a].items()), reverse=True)
        for j, (c, b) in enumerate(op):
            segunda = op[1][0] if len(op) > 1 else 0
            if j == 0 and c > 1.5 * segunda and c > min(len(km[a]), len(km[b])) / 3:
                homologos.add(frozenset((a, b)))
            else:
                repeticion.add(frozenset((a, b)))
    return homologos, repeticion - homologos


# ------------------------------------------------------------- Kernighan-Lin
def kernighan_lin(nodos, peso, reinicios=100, semilla=0):
    """Bisección que minimiza el peso cortado. peso: {frozenset((a, b)): valor}.

    En cada pasada intercambia el par de mayor ganancia, lo bloquea y repite; al
    final conserva solo el prefijo de intercambios con mejor ganancia acumulada."""
    nodos = sorted(nodos)
    if len(nodos) % 2:
        nodos.append(None)                       # nodo ficticio sin enlaces
    w = lambda a, b: peso.get(frozenset((a, b)), 0) if a != b else 0
    rng = random.Random(semilla)
    mejor, mejor_corte = None, None
    for _ in range(reinicios):
        mezcla = nodos[:]
        rng.shuffle(mezcla)
        A, B = set(mezcla[::2]), set(mezcla[1::2])
        while True:
            D = {}
            for X, Y in ((A, B), (B, A)):
                for a in X:
                    D[a] = sum(w(a, y) for y in Y) - sum(w(a, x) for x in X)
            libA, libB, pasos = set(A), set(B), []
            while libA and libB:
                gan, a, b = max(((D[a] + D[b] - 2 * w(a, b), a, b) for a in libA for b in libB),
                                key=lambda t: t[0])
                pasos.append((gan, a, b))
                libA.discard(a)
                libB.discard(b)
                for x in libA:
                    D[x] += 2 * w(x, a) - 2 * w(x, b)
                for y in libB:
                    D[y] += 2 * w(y, b) - 2 * w(y, a)
            acum = top = corte = 0
            for i, (gan, _, _) in enumerate(pasos, 1):
                acum += gan
                if acum > top + 1e-9:
                    top, corte = acum, i
            if not corte:
                break
            for _, a, b in pasos[:corte]:
                A.remove(a); B.remove(b)
                A.add(b); B.add(a)
        c = sum(w(a, b) for a in A for b in B)
        if mejor_corte is None or c < mejor_corte - 1e-9:
            mejor_corte, mejor = c, (A - {None}, B - {None})
    return mejor, mejor_corte


# ------------------------------------------------------------------- fasear
def fasear(g, alineados, semilla=0):
    cob = cobertura_haploide(g)
    simple = {n for n, c in g.cob.items() if c < 1.5 * cob and n not in g.suc[n]}
    grandes = sorted(n for n in simple if len(g.sec[n]) >= MIN_NODO)
    homologos, repeticion = grafo_homologia(g, grandes)

    contactos = Counter()                        # solo pares con ambos extremos únicos
    for la, lb, unicos in alineados:
        a, b = la[0][0], lb[0][0]
        if unicos and a != b:
            contactos[frozenset((a, b))] += 1

    conj = set(grandes)
    peso = {e: c for e, c in contactos.items() if e <= conj and e not in repeticion}
    pmax = max(peso.values(), default=1)
    for e in homologos:
        peso[e] = -10 * pmax

    fase, corte = {}, 0
    if len(grandes) >= 2:
        (A, B), corte = kernighan_lin(grandes, peso, semilla=semilla)
        fase = {n: 1 for n in A} | {n: 2 for n in B}
    # nodos cortos: se asignan si un haplotipo gana 2.5 veces al otro
    for n in simple - conj:
        c = {1: 0, 2: 0}
        for m in grandes:
            c[fase.get(m, 1)] += contactos.get(frozenset((n, m)), 0)
        hi = 1 if c[1] >= c[2] else 2
        if c[hi] >= 3 and c[hi] >= 2.5 * c[3 - hi]:
            fase[n] = hi
    return dict(fase=fase, grandes=grandes, homologos=homologos, repeticion=repeticion,
                contactos=contactos, peso=peso, corte=corte, cobertura=cob)
