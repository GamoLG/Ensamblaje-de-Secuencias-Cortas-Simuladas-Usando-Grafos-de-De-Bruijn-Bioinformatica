"""
Motor vectorizado (NumPy) para cromosomas completos.

Hace lo mismo que grafo.py, pero sobre arreglos y con las DOS hebras del ADN: el grafo
contiene cada secuencia y su complemento inverso, y cada nodo conoce a su "espejo".
Las bases se codifican A=0, C=1, G=2, T=3, así el complemento de x es 3-x.
"""
import heapq
from collections import Counter, defaultdict

import numpy as np

from .grafo import Grafo

U = np.uint64
KA = 31                                         # tamaño de ancla
_COD = np.full(256, 255, np.uint8)
_COD[list(b"ACGT")] = [0, 1, 2, 3]
_LET = np.frombuffer(b"ACGT", np.uint8)
_TR = str.maketrans("ACGT", "TGCA")


def codificar(s):
    return _COD[np.frombuffer(s.encode(), np.uint8)]


def letras(c):
    return _LET[c].tobytes().decode()


def rc(s):
    return s.translate(_TR)[::-1]


class Lecturas:
    """Todas las lecturas en un solo arreglo; la i va de ini[i] a ini[i+1]."""

    def __init__(self, lista):
        self.ini = np.concatenate([[0], np.cumsum([len(x) for x in lista])]).astype(np.int64)
        self.cod = np.concatenate(lista) if lista else np.zeros(0, np.uint8)

    def __len__(self):
        return len(self.ini) - 1

    def bloques(self, tam=16_000_000):
        """Grupos de lecturas completas de hasta 'tam' bases: (primera, última)."""
        a = 0
        while a < len(self):
            b = max(a + 1, int(np.searchsorted(self.ini, self.ini[a] + tam, "right")) - 1)
            yield a, b
            a = b


def _validos(ini, k):
    """Posiciones donde un k-mer cabe entero en su lectura, y número de lectura."""
    largo = np.diff(ini)
    lect = np.repeat(np.arange(len(largo)), largo)
    pos = np.arange(ini[-1] - ini[0])
    return (ini[1:] - ini[0])[lect] - pos >= k, lect


def _ventanas(f, r, k, unir):
    """Valor de cada ventana de largo k en ambas hebras, duplicando tamaños."""
    acF = acR = None
    pot, na, w = (f, r), 0, 1
    while True:
        if k & w:
            if acF is None:
                acF, acR, na = pot[0], pot[1], w
            else:
                acF, acR = unir(pot[0], pot[1], w, acF, acR, na)
                na += w
        w *= 2
        if w > k:
            break
        pot = unir(*pot, w // 2, *pot, w // 2)
    n = len(f)
    return tuple(np.concatenate([x, np.zeros(n - len(x), U)]) for x in (acF, acR))


def kmers31(c):
    """K-mers de 31 empaquetados en 62 bits: (hebra directa, complemento inverso)."""
    def unir(fa, ra, a, fb, rb, b):
        n = min(len(fa), len(fb) - a)
        if n <= 0:
            return np.zeros(0, U), np.zeros(0, U)
        return fa[:n] << U(2 * b) | fb[a:a + n], rb[a:a + n] << U(2 * a) | ra[:n]
    return _ventanas(c.astype(U), (3 - c).astype(U), KA, unir)


_B = 0x9E3779B97F4A7C15 | 1
_TAB = np.array([0x8F14E45FCEEA167A, 0x1B873593CC9E2D51, 0xD6E8FEB86659FD93, 0x632BE59BD9B4E019], U)


def hashes(c, k):
    """Hash polinomial de 64 bits de cada ventana de largo k, en ambas hebras."""
    pw = lambda e: U(pow(_B, e, 1 << 64))

    def unir(fa, ra, a, fb, rb, b):
        n = min(len(fa), len(fb) - a)
        if n <= 0:
            return np.zeros(0, U), np.zeros(0, U)
        return fa[:n] * pw(b) + fb[a:a + n], rb[a:a + n] * pw(a) + ra[:n]
    return _ventanas(_TAB[c], _TAB[3 - c], k, unir)


def _mezcla(x):
    x = x * U(0xFF51AFD7ED558CCD)
    return x ^ (x >> U(32))


def _sumar(ac, claves, cuentas, pos):
    """Mezcla (claves, cuentas, posición) con lo acumulado, sumando repetidos."""
    if ac is not None:
        claves, cuentas, pos = (np.concatenate(t) for t in zip(ac, (claves, cuentas, pos)))
    o = np.argsort(claves, kind="stable")
    claves = claves[o]
    corte = np.flatnonzero(np.concatenate([[True], claves[1:] != claves[:-1]])) if len(claves) else np.zeros(0, int)
    return (claves[corte], np.add.reduceat(cuentas[o], corte) if len(corte) else cuentas[:0], pos[o][corte])


def contar(lect, k, valores, minimo):
    """K-mers canónicos con al menos 'minimo' copias: (clave, cuentas, posición de ejemplo)."""
    ac = None
    for a, b in lect.bloques():
        base = lect.ini[a]
        c = lect.cod[base:lect.ini[b]]
        f, r = valores(c)
        ok = np.flatnonzero(_validos(lect.ini[a:b + 1], k)[0])
        ac = _sumar(ac, np.minimum(f, r)[ok], np.ones(len(ok), np.int32), ok + base)
    s = ac[1] >= minimo
    return tuple(x[s] for x in ac)


# ---------------------------------------------------------------- corrección
def corregir(lect, minimo=4, rondas=3):
    """Corrige en el sitio las sustituciones de las lecturas LA (k-mers débiles)."""
    solidos = contar(lect, KA, kmers31, minimo)[0]
    nb = max(20, int(np.ceil(np.log2(64 * max(len(solidos), 1)))))
    tabla = np.zeros(1 << (nb - 3), np.uint8)
    donde = lambda x: _mezcla(x) >> U(64 - nb)
    h = donde(solidos)
    np.bitwise_or.at(tabla, h >> U(3), np.left_shift(np.uint8(1), (h & U(7)).astype(np.uint8)))

    def quiza(x):
        h = donde(x)
        return (tabla[h >> U(3)] >> (h & U(7)).astype(np.uint8)) & 1 > 0

    def es_solido(f, r):
        x = np.minimum(f, r)
        i = np.minimum(np.searchsorted(solidos, x), len(solidos) - 1)
        return solidos[i] == x

    total = 0
    for a, b in lect.bloques():
        base = lect.ini[a]
        c = lect.cod[base:lect.ini[b]]
        val = _validos(lect.ini[a:b + 1], KA)[0]
        for _ in range(rondas):
            f, r = kmers31(c)
            debil = val & ~quiza(np.minimum(f, r))
            cs = np.concatenate([[0], np.cumsum(debil)])      # la tabla puede dar falsos "sólido":
            n = len(c)                                        # cerca de un débil se verifica exacto
            p = np.arange(n)
            cerca = np.flatnonzero(val & ~debil & (cs[np.minimum(p + 32, n)] > cs[np.maximum(p - 31, 0)]))
            debil[cerca] = ~es_solido(f[cerca], r[cerca])
            d = np.diff(np.concatenate([[0], debil.view(np.int8), [0]]))
            ini, fin = np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1
            previo = (ini > 0) & val[ini - 1]
            sigue = (fin + 1 < n) & val[np.minimum(fin + 1, n - 1)]
            usa = previo | sigue
            ini, fin, previo = ini[usa], fin[usa], previo[usa]
            if not len(ini):
                break
            pos = np.where(previo, ini + KA - 1, fin)
            # dos k-mers que contienen la base dudosa: el del borde y otro 10 posiciones adentro
            k1 = np.where(previo, ini, fin)
            k2 = np.where(previo, np.minimum(ini + 10, fin), np.maximum(fin - 10, ini))
            buenos, nuevo = np.zeros(len(pos), int), np.zeros(len(pos), np.uint8)
            for s in (1, 2, 3):
                x = (c[pos] + s) % 4
                dif = (c[pos] ^ x).astype(U)
                ok = np.ones(len(pos), bool)
                for q in (k1, k2):
                    j = (pos - q).astype(U)                   # lugar de la base dentro del k-mer
                    ok &= es_solido(f[q] ^ dif << U(2) * (U(KA - 1) - j), r[q] ^ dif << U(2) * j)
                buenos += ok
                nuevo[ok] = x[ok]
            si = buenos == 1
            c[pos[si]] = nuevo[si]
            total += int(si.sum())
            if not si.any():
                break
    return total


# --------------------------------------------------------------------- grafo
def construir(lect, k, minimo=2):
    """Grafo de De Bruijn compactado, con las dos hebras."""
    _, cta, pos = contar(lect, k, lambda c: hashes(c, k), minimo)
    o = np.argsort(pos)
    cta, pos = cta[o], pos[o]
    M = len(pos)
    P, S = np.empty(2 * M, U), np.empty(2 * M, U)             # hash del prefijo y sufijo (k-1)
    for a, b in lect.bloques():
        base, i, j = lect.ini[a], *np.searchsorted(pos, [lect.ini[a], lect.ini[b]])
        if i == j:
            continue
        f, r = hashes(lect.cod[base:lect.ini[b]], k - 1)
        p = pos[i:j] - base
        P[i:j], S[i:j], P[M + i:M + j], S[M + i:M + j] = f[p], f[p + 1], r[p + 1], r[p]
        del f, r
    ult = np.concatenate([lect.cod[pos + k - 1], 3 - lect.cod[pos]])
    oP, oS = np.argsort(P), np.argsort(S)
    Po, So = P[oP], S[oS]
    a = np.empty(2 * M, np.int64); g1 = np.empty(2 * M, np.int32)
    a[oS] = np.searchsorted(Po, So, "left")
    g1[oS] = np.searchsorted(Po, So, "right") - a[oS]         # salidas
    g2 = np.empty(2 * M, np.int32)
    g2[oP] = np.searchsorted(So, Po, "right") - np.searchsorted(So, Po, "left")   # entradas
    del So, oS
    i = np.flatnonzero(g1 == 1)
    j = oP[a[i]]
    si = (g2[j] == 1) & (j != (i + M) % (2 * M)) & (i != j)
    i, j = i[si], j[si]
    prev = np.arange(2 * M)
    prev[j] = i
    while True:                                               # salto de punteros hasta la cabeza
        ptr, dist = prev.copy(), (prev != np.arange(2 * M)).astype(np.int64)
        for _ in range(int(np.ceil(np.log2(2 * M + 2))) + 1):
            dist += dist[ptr]
            ptr = ptr[ptr]
        mal = prev[ptr] != ptr                                # ciclos cerrados: se cortan en un punto
        if not mal.any():
            break
        libre = np.flatnonzero(mal)
        while len(libre):
            x = libre[0]; cic = [x]; y = prev[x]
            while y != x:
                cic.append(y); y = prev[y]
            prev[x] = x
            libre = np.setdiff1d(libre, cic)
    o = np.lexsort((dist, ptr))
    corte = np.flatnonzero(dist[o] == 0)
    fin = np.append(corte[1:], 2 * M)
    cob = np.add.reduceat(np.concatenate([cta, cta])[o].astype(float), corte) / (fin - corte)
    txt = _LET[ult[o]].tobytes().decode()
    g, id_cab = Grafo(k), {}
    colas = []
    for x, y, cb in zip(corte.tolist(), fin.tolist(), cob.tolist()):
        n = int(o[x])
        q = int(pos[n % M])
        pre = lect.cod[q:q + k - 1] if n < M else 3 - lect.cod[q + 1:q + k][::-1]
        v = g.nuevo(letras(pre) + txt[x:y], cb)
        id_cab[n] = v
        colas.append((v, int(o[y - 1])))
    for v, t in colas:
        for w in oP[a[t]:a[t] + g1[t]].tolist():
            if w in id_cab:
                g.unir(v, id_cab[w])
    return g


def espejos(g):
    """nodo -> nodo con la secuencia complementaria inversa."""
    d = {s: n for n, s in g.sec.items()}
    return {n: d.get(rc(s)) for n, s in g.sec.items()}


def cobertura_haplotipo(g, minimo=0):
    """Cobertura de UN haplotipo. En un grafo diploide hay dos picos (c y 2c): si la
    mitad del pico mayor también es un pico, se toma esa mitad."""
    ns = [n for n in g.sec if len(g.sec[n]) >= minimo]
    c = np.array([g.cob[n] for n in ns])
    w = np.array([len(g.sec[n]) - g.k + 1 for n in ns], float)
    h = np.bincount(np.minimum(c, 400).round().astype(int), w, 401)
    h = np.convolve(h, np.ones(7) / 7, "same")
    h[:5] = 0
    p = int(h.argmax())
    m = p // 2
    zona = h[max(m - 4, 5):m + 5]
    if len(zona) and zona.max() > 0.08 * h[p] and zona.max() > 1.5 * h[int(p * 0.72)]:
        p = max(m - 4, 5) + int(zona.argmax())
    cerca = np.abs(c - p) < 0.3 * p
    return float((c[cerca] * w[cerca]).sum() / w[cerca].sum())


# -------------------------------------------------------------------- anclas
class Indice:
    """K-mers de 31 del grafo, ordenados: valor, nodo, posición y cuántas veces está."""

    def __init__(self, g, muestreo=1, maximo=1):
        self.ids = np.array(list(g.sec), np.int64)
        ini = np.concatenate([[0], np.cumsum([len(g.sec[n]) for n in self.ids])]).astype(np.int64)
        cod = codificar("".join(g.sec[n] for n in self.ids))
        f, r = kmers31(cod)
        ok, nd = _validos(ini, KA)
        self.m = muestreo
        i = np.flatnonzero(ok & self.toca(f, r))
        km = f[i]
        o = np.argsort(km, kind="stable")
        km, i = km[o], i[o]
        corte = np.flatnonzero(np.concatenate([[True], km[1:] != km[:-1]]))
        veces = np.diff(np.append(corte, len(km)))
        si = np.repeat(veces <= maximo, veces)
        self.km, self.nodo, self.pos = km[si], self.ids[nd[i[si]]], i[si] - ini[nd[i[si]]]
        self.veces = np.repeat(veces, veces)[si]

    def toca(self, f, r):
        if self.m == 1:
            return np.ones(len(f), bool)
        return _mezcla(np.minimum(f, r)) % U(self.m) == 0

    def buscar(self, x):
        """Índice del primer lugar de cada k-mer, o -1."""
        if not len(self.km):
            return np.full(len(x), -1)
        i = np.minimum(np.searchsorted(self.km, x), len(self.km) - 1)
        return np.where(self.km[i] == x, i, -1)


def visitas(lect, idx):
    """Recorrido de cada lectura por el grafo, resumido en tramos sobre una misma diagonal.
    Columnas: lectura, nodo, p0, q0, p1, q1, anclas (p en el nodo, q en la lectura)."""
    out = []
    for a, b in lect.bloques():
        ini = lect.ini[a:b + 1]
        f, r = kmers31(lect.cod[ini[0]:ini[-1]])
        ok, le = _validos(ini, KA)
        i = np.flatnonzero(ok & idx.toca(f, r))
        j = idx.buscar(f[i])
        i, j = i[j >= 0], j[j >= 0]
        if not len(i):
            continue
        le, n, p = le[i], idx.nodo[j], idx.pos[j]
        q = i - (ini - ini[0])[le]
        dg = p - q
        nuevo = np.concatenate([[True], (le[1:] != le[:-1]) | (n[1:] != n[:-1]) | (np.abs(np.diff(dg)) > 50)])
        x = np.flatnonzero(nuevo)
        y = np.append(x[1:], len(i)) - 1
        out.append(np.stack([le[x] + a, n[x], p[x], q[x], p[y], q[y], y - x + 1], 1))
    return np.concatenate(out) if out else np.zeros((0, 7), np.int64)


# ------------------------------------------------------------------- puentes
def _grupos(clave):
    """Orden y cortes para agrupar por clave."""
    o = np.argsort(clave, kind="stable")
    k = clave[o]
    c = np.flatnonzero(np.concatenate([[True], k[1:] != k[:-1]])) if len(k) else np.zeros(0, int)
    return o, c, np.append(c[1:], len(k)).astype(int) if len(k) else c


def puentear(g, lect, exactas, min_nodo, mapa=None, copias=1, muestreo=2, min_apoyo=3, razon=3):
    """Une cada nodo de una sola copia con el siguiente que tocan las lecturas.

    En un grafo diploide las ramas de cada burbuja son nodos de una sola copia (un
    haplotipo), así que estos puentes también FASEAN las variantes que comparten lectura.
    Con las UL (exactas=False) el tramo intermedio se busca en 'mapa': el grafo inicial, que
    conserva todos los caminos, y su índice de anclas.
    Con copias=2 une los nodos homocigotos (cobertura doble) dentro de un tramo igual en
    ambos haplotipos; ahí la lectura no dice de cuál es, pero sí qué viene después."""
    S, hap, esp = g.k - 1, cobertura_haplotipo(g), espejos(g)
    N = g._id + 1
    lar = np.zeros(N, np.int64); esj = np.zeros(N, np.int64); uni = np.zeros(N, bool)
    for n, s in g.sec.items():
        lar[n] = len(s)
        esj[n] = esp[n] or 0
        uni[n] = len(s) >= min_nodo and (copias - 0.5) * hap < g.cob[n] < (copias + 0.5) * hap and n not in g.suc[n] \
            and esp[n] not in (None, n)
    iniciales = np.flatnonzero(uni).tolist()
    idx = Indice(g, muestreo)
    v = visitas(lect, idx)
    tam = np.diff(lect.ini)
    v = v[(v[:, 6] >= (2 if exactas else 4)) & _completas(v, idx, tam, 5 if exactas else 40)]

    while True:
        w = _compatibles(v[uni[v[:, 1]]], lar, S + (10 if exactas else 150))
        i = np.flatnonzero((w[1:, 0] == w[:-1, 0]))
        a, b = w[i], w[i + 1]
        fin_u, ini_v = a[:, 5] + lar[a[:, 1]] - a[:, 4], b[:, 3] - b[:, 2]
        h = ini_v - fin_u
        si = ~((a[:, 1] == b[:, 1]) & (h < -S))
        a, b, fin_u, ini_v, h = a[si], b[si], fin_u[si], ini_v[si], h[si]
        u, z = a[:, 1], b[:, 1]
        # cada voto vale también para la hebra contraria
        clave = np.concatenate([u * N + z, esj[z] * N + esj[u]])
        cl, ct = np.unique(clave, return_counts=True)
        cu, cz = cl // N, cl % N
        mejor, falsos = {}, set()
        for lado, este, otro in (("s", cu, cz), ("e", cz, cu)):
            o = np.lexsort((-ct, este))
            e, t, c = este[o], otro[o], ct[o]
            p = np.flatnonzero(np.concatenate([[True], e[1:] != e[:-1]])) if len(e) else np.zeros(0, int)
            for x, f in zip(p.tolist(), np.append(p[1:], len(e)).tolist() if len(e) else []):
                n1, n2 = int(c[x]), int(c[x + 1]) if f - x > 1 else 0
                if n2 >= min_apoyo and n1 < 5 * n2:
                    falsos.add(int(e[x]))
                if n1 >= min_apoyo and n1 >= razon * n2:
                    mejor[lado, int(e[x])] = int(t[x])
        if not falsos:
            break
        # Dos continuaciones bien apoyadas: no era de una sola copia. En cada vecindario
        # se degrada primero el corto con más cobertura; los demás se vuelven a votar.
        vec = defaultdict(set)
        for x, y in zip(cu.tolist(), cz.tolist()):
            vec[x].add(y); vec[y].add(x)
        tocado = set()
        for n in sorted(falsos, key=lambda n: (lar[n] > 5000, -g.cob[n], lar[n], n)):
            m = int(esj[n])
            if n in tocado or m in tocado:
                continue
            uni[n] = uni[m] = False
            tocado |= {n, m} | vec[n] | vec[m]

    # votos agrupados por pareja, para sacar el relleno
    cl1 = u * N + z
    o, c0, c1 = _grupos(cl1)
    grupo = {int(cl1[o[x]]): (x, y) for x, y in zip(c0, c1)}
    votos = lambda x, y: o[slice(*grupo.get(x * N + y, (0, 0)))]
    trozo = lambda i: letras(lect.cod[lect.ini[a[i, 0]] + max(fin_u[i], 0):lect.ini[a[i, 0]] + max(ini_v[i], 0)])
    puentes, hechos = [], set()
    for (lado, x), y in mejor.items():
        if lado != "s" or mejor.get(("e", y)) != x or (x, y) in hechos:
            continue
        mx, my = int(esj[x]), int(esj[y])
        hechos |= {(x, y), (my, mx)}
        dir_, inv = votos(x, y), votos(my, mx) if (my, mx) != (x, y) else []
        hs = sorted([int(h[i]) for i in dir_] + [int(h[i]) for i in inv])
        if exactas:
            c = Counter((int(h[i]), trozo(i)) for i in dir_)
            c.update((int(h[i]), rc(trozo(i))) for i in inv)
            (hh, rel), n = c.most_common(1)[0]
            if n < min_apoyo or hh < -S:
                continue
        else:
            r = _ruta_en_mapa(mapa, g.sec[x], g.sec[y], [trozo(i) for i in dir_] + [rc(trozo(i)) for i in inv],
                              hs[len(hs) // 2])
            if r is None:
                continue
            hh, rel = r
        if hh == -S and g.suc[x] == {y} and g.pre[y] == {x}:
            continue
        puentes.append((x, y, hh, rel))
        if (my, mx) != (x, y):
            puentes.append((my, mx, hh, rc(rel)))

    for x, y, hh, rel in puentes:
        _separar(g, x, True); _separar(g, y, False)
    for x, y, hh, rel in puentes:
        if hh == -S:
            g.unir(x, y)
        else:
            sx, sy = g.sec[x], g.sec[y]
            m = g.nuevo(sx[-S:] + rel + sy[:S] if hh >= 0 else sx[-S:] + sy[-hh:S], copias * hap)
            g.unir(x, m); g.unir(m, y)

    ext = 0
    if copias == 1:
        ext = _extremos(g, lect, v, uni, lar, esj, tam, {x for x, *_ in puentes}, hap, None if exactas else mapa)
    # se conservan los nodos nuevos, los de una sola copia y cualquier pieza larga que lo pareciera
    _podar(g, [n for n in g.sec if n >= N or uni[n]] + [n for n in iniciales if not uni[n] and lar[n] > 20_000]
           + ([n for n in g.sec if n < N and g.cob[n] < 1.5 * hap and lar[n] >= 500] if copias == 2 else []))
    g.compactar()
    return len(puentes) // 2, ext


def mejor_camino(mapa, u, v, vistos, n, hueco, max_estados=60_000):
    """Camino de u a v con más apoyo, por programación dinámica sobre (nodo, distancia a u).

    Cada nodo suma las lecturas que lo vieron a esa distancia y resta lo que se esperaría
    ver: que ninguna lectura toque un nodo reconocible es evidencia en contra. Se guardan
    las dos mejores puntuaciones; sin un margen claro entre ambas, no se decide."""
    g0, idx, anclas = mapa
    S, tol = g0.k - 1, 40 + 0.03 * abs(hueco)
    aporte = lambda y, d: (sum(abs(e - d) <= 40 + 0.01 * abs(d) for e in vistos.get(y, ()))
                           - (0.3 * n if anclas.get(y, 0) >= 15 else 0))
    # estado -> [(puntos, anterior)] con las dos mejores llegadas
    est, cola, listos = {(u, -S): [(0.0, None)]}, [(-S, u)], set()
    while cola:
        d, x = heapq.heappop(cola)
        if (x, d) in listos:
            continue
        listos.add((x, d))
        if len(listos) > max_estados:
            return None
        if x == v and d > -S:
            continue
        for y in g0.suc[x]:
            if y == v:
                if abs(d - hueco) > tol:
                    continue
                e, extra = (v, d + 0.5), 0.0                  # medio punto: marca de llegada
            else:
                e, extra = (y, d + len(g0.sec[y]) - S), aporte(y, d)
                if e[1] > hueco + tol:
                    continue
            l = est.setdefault(e, [])
            for i, (p, _) in enumerate(est[x, d]):
                l.append((p + extra, (x, d, i)))
            l.sort(key=lambda t: -t[0])
            del l[2:]
            if y != v:
                heapq.heappush(cola, (e[1], y))
    fines = sorted(((p, e, i) for e, l in est.items() if e[0] == v and e[1] % 1 == 0.5
                    for i, (p, _) in enumerate(l)), key=lambda t: -t[0])
    if not fines or (len(fines) > 1 and fines[0][0] - fines[1][0] < max(1.5, 0.25 * n)):
        return None
    _, (x, d), i = fines[0]
    cam = [v]
    ant = est[x, d][i][1]
    while ant:
        x, d, i = ant
        cam.append(x)
        ant = est[x, d][i][1]
    return cam[::-1]


def preparar_mapa(g):
    """Grafo inicial, su índice de anclas y cuántas anclas propias tiene cada nodo."""
    idx = Indice(g)
    n, c = np.unique(idx.nodo, return_counts=True)
    return g.copia(), idx, dict(zip(n.tolist(), c.tolist()))


def _borde(mapa, s, final):
    """(nodo del mapa donde termina -o empieza- s, bases del nodo más allá de ese borde).
    Parte del ancla única más cercana al borde y sigue el grafo comparando con s."""
    g0, idx, _ = mapa
    S, z = g0.k - 1, s[-3000:] if final else s[:3000]
    j = idx.buscar(kmers31(codificar(z))[0][:len(z) - KA + 1])
    si = np.flatnonzero(j >= 0)
    if not len(si):
        return None
    i = int(si[-1] if final else si[0])
    n, p = int(idx.nodo[j[i]]), int(idx.pos[j[i]])
    ini, fin = i - p, i - p + len(g0.sec[n])                  # dónde queda el nodo sobre z
    for _ in range(100):
        if (fin >= len(z)) if final else (ini <= 0):
            return n, (fin - len(z) if final else -ini)
        for y in (g0.suc[n] if final else g0.pre[n]):
            t = g0.sec[y]
            if final:
                x = z[fin - S:fin - S + len(t)]
                if t.startswith(x):
                    n, fin = y, fin - S + len(t)
                    break
            else:
                x = z[max(ini + S - len(t), 0):ini + S]
                if t.endswith(x):
                    n, ini = y, ini + S - len(t)
                    break
        else:
            return None
    return None


def _ruta_en_mapa(mapa, su, sv, trozos, hueco):
    """Secuencia que falta entre el final de su y el comienzo de sv, según el grafo inicial
    y el consenso de los trozos de lectura UL. Devuelve (hueco, relleno) o None."""
    g0, idx, _ = mapa
    a, b = _borde(mapa, su, True), _borde(mapa, sv, False)
    if not a or not b:
        return None
    (na, ra), (nb, rb) = a, b
    vistos = defaultdict(list)
    lect = [codificar(t) for t in trozos if len(t) >= KA]
    if lect:
        for _, n, p, q, _, _, c in visitas(Lecturas(lect), idx).tolist():
            if c >= 3:
                vistos[n].append(q - p - ra)                  # distancia al final del nodo na
    cam = mejor_camino(mapa, na, nb, vistos, len(trozos), hueco - ra - rb)
    if cam is None:
        return None
    s = g0.secuencia(cam)
    i, f = len(g0.sec[na]) - ra, len(s) - len(g0.sec[nb]) + rb
    return f - i, s[i:f] if f > i else ""


def _completas(v, idx, tam, faltan):
    """¿La visita recorre el nodo como debe? Una lectura que pertenece al nodo entra por su
    borde o empieza dentro, y sale igual. Si aparece a mitad de camino saltándose anclas,
    viene del otro haplotipo (o de otro cromosoma) y solo coincide en un trozo."""
    G = 1 << 34
    lugares = np.sort(idx.nodo * G + idx.pos)                 # anclas ordenadas por nodo y posición
    cuantas = lambda n, a, b: np.searchsorted(lugares, n * G + b) - np.searchsorted(lugares, n * G + a)
    n, p0, q0, p1, q1 = v[:, 1], v[:, 2], v[:, 3], v[:, 4], v[:, 5]
    antes = cuantas(n, np.maximum(p0 - q0, 0), p0)
    despues = cuantas(n, p1 + 1, p1 + np.maximum(tam[v[:, 0]] - KA - q1, 0) + 1)
    return (antes <= faltan) & (despues <= faltan)


def _compatibles(w, lar, margen):
    """Quita visitas imposibles: dos nodos distintos no pueden ocupar el mismo tramo de una
    lectura. Pasa cuando un haplotipo quedó más corto y la lectura toca la copia homóloga;
    de las dos visitas se conserva la que tiene más anclas."""
    for _ in range(20):
        a, b = w[:-1], w[1:]
        h = (b[:, 3] - b[:, 2]) - (a[:, 5] + lar[a[:, 1]] - a[:, 4])
        mal = np.flatnonzero((a[:, 0] == b[:, 0]) & (a[:, 1] != b[:, 1]) & (h < -margen))
        if not len(mal):
            break
        w = np.delete(w, np.unique(np.where(w[mal, 6] < w[mal + 1, 6], mal, mal + 1)), 0)
    return w


def puentear_frontera(g, lect, mapa, exactas, min_hap=500, min_hom=2000, min_apoyo=3, razon=3):
    """Une los DOS haplotipos con el tramo homocigoto que viene después (u1, u2 -> H), cuando
    en la frontera hay una repetición. Solo actúa si encuentra exactamente dos nodos para H."""
    S, hap, esp = g.k - 1, cobertura_haplotipo(g), espejos(g)
    N = g._id + 1
    lar, clase = np.zeros(N, np.int64), np.zeros(N, np.int8)
    for n, s in g.sec.items():
        lar[n] = len(s)
        c = g.cob[n] / hap
        if esp[n] in (None, n) or n in g.suc[n]:
            continue
        clase[n] = 1 if 0.5 < c < 1.5 and len(s) >= min_hap else 2 if 1.5 <= c < 2.5 and len(s) >= min_hom else 0
    idx = Indice(g, 2)
    v = visitas(lect, idx)
    v = v[(v[:, 6] >= (2 if exactas else 4)) & (clase[v[:, 1]] > 0)
          & _completas(v, idx, np.diff(lect.ini), 5 if exactas else 40)]
    w = _compatibles(v, lar, S + (10 if exactas else 150))
    votos = defaultdict(lambda: defaultdict(list))            # u -> v -> [(hueco, relleno)]
    i = np.flatnonzero(w[1:, 0] == w[:-1, 0])
    for a, b in zip(w[i].tolist(), w[i + 1].tolist()):
        fin_u, ini_v = a[5] + int(lar[a[1]]) - a[4], b[3] - b[2]
        if a[1] == b[1] and ini_v - fin_u < -S:
            continue                                          # sigue en el mismo nodo
        t = letras(lect.cod[lect.ini[a[0]] + max(fin_u, 0):lect.ini[a[0]] + max(ini_v, 0)])
        votos[a[1]][b[1]].append((ini_v - fin_u, t))
        votos[esp[b[1]]][esp[a[1]]].append((ini_v - fin_u, rc(t)))
    hacia = defaultdict(list)
    for u, d in votos.items():
        if clase[u] != 1:
            continue
        op = sorted(((len(x), z) for z, x in d.items()), reverse=True)
        if clase[op[0][1]] == 2 and op[0][0] >= min_apoyo and (len(op) == 1 or op[0][0] >= razon * op[1][0]):
            hacia[op[0][1]].append(u)
    n_p = 0
    for H, us in sorted(hacia.items()):
        if len(us) != 2 or all(g.suc[u] == {H} for u in us) or esp[H] == H:
            continue
        rel = []
        for u in us:
            x = votos[u][H]
            if exactas:
                r, n = Counter(x).most_common(1)[0]
                r = r if n >= min_apoyo else None
            else:
                r = _ruta_en_mapa(mapa, g.sec[u], g.sec[H], [t for _, t in x], sorted(h for h, _ in x)[len(x) // 2])
            rel.append(r)
        if None in rel or any(h < -S for h, _ in rel):
            continue
        _separar(g, H, False); _separar(g, esp[H], True)
        for u, (h, t) in zip(us, rel):
            _separar(g, u, True); _separar(g, esp[u], False)
            m = g.nuevo(g.sec[u][-S:] + t + g.sec[H][:S] if h >= 0 else g.sec[u][-S:] + g.sec[H][-h:S], hap)
            g.unir(u, m); g.unir(m, H)
            if esp[u] in g.sec and esp[H] in g.sec:
                m2 = g.nuevo(rc(g.sec[m]), hap)
                g.unir(esp[H], m2); g.unir(m2, esp[u])
        n_p += 2
    _podar(g, [n for n in g.sec if n >= N or clase[n]])
    g.compactar()
    return n_p


def _separar(g, n, salida):
    ida, vuelta = (g.suc, g.pre) if salida else (g.pre, g.suc)
    for x in list(ida[n]):
        ida[n].discard(x)
        vuelta[x].discard(n)


def _extremos(g, lect, v, uni, lar, esj, tam, con_puente, hap, mapa, min_apoyo=4):
    """Final de cromosoma: varias lecturas que pasan por el nodo terminan en la MISMA base,
    porque ahí se acaba la molécula. Se extiende el nodo hasta ese punto. Con las UL el
    final es aproximado, y la secuencia se toma del grafo inicial hasta un nodo sin salida."""
    w = _compatibles(v[uni[v[:, 1]]], lar, g.k - 1 + (10 if mapa is None else 150))
    if not len(w):
        return 0
    cambio = w[1:, 0] != w[:-1, 0]
    ultimo, primero = np.append(cambio, True), np.insert(cambio, 0, True)
    colas = defaultdict(list)
    for r, n, _, _, p, q, _ in w[ultimo].tolist():
        colas[n].append((int(tam[r] - (q + lar[n] - p)), r, False))
    for r, n, p, q, _, _, _ in w[primero].tolist():
        colas[int(esj[n])].append((int(q - p), r, True))

    def cola(x, r, inv):
        s = lect.cod[lect.ini[r]:lect.ini[r + 1]]
        return rc(letras(s[:x])) if inv else letras(s[-x:])
    n_ext = 0
    for n, c in colas.items():
        if n in con_puente or n not in g.sec or (mapa and tiene_final(g, n)):
            continue
        L = max(x for x, _, _ in c)
        final = [t for t in c if t[0] >= L - (0 if mapa is None else 60 + 0.01 * L)]
        if len(final) < min_apoyo or L <= 0:
            continue
        if mapa is None:
            t, k = Counter(cola(*x) for x in final).most_common(1)[0]
            if k < 3:
                continue
        else:
            t = _final_en_mapa(mapa, g.sec[n], [cola(*x) for x in final], sorted(x for x, _, _ in final)[len(final) // 2])
            if not t:
                continue
        for y in (n, int(esj[n])):
            _separar(g, y, y == n)
        m = g.nuevo(g.sec[n][-(g.k - 1):] + t, hap)
        g.unir(n, m)
        m2 = g.nuevo(rc(g.sec[m]), hap)
        g.unir(m2, int(esj[n]))
        n_ext += 1
    return n_ext


def tiene_final(g, n):
    """El nodo ya termina en un telómero (no hay nada más allá)."""
    s = g.sec[n][-120:]
    return s.count("G") + s.count("T") >= 114


def _final_en_mapa(mapa, su, colas, largo):
    g0, idx, _ = mapa
    a = _borde(mapa, su, True)
    if a is None:
        return None
    na, ra = a
    vistos = defaultdict(list)
    for _, n, p, q, _, _, c in visitas(Lecturas([codificar(t) for t in colas]), idx).tolist():
        if c >= 3:
            vistos[n].append(q - p - ra)
    finales = [n for n in vistos if not g0.suc[n] and len(vistos[n]) >= 2]
    if len(finales) != 1:
        return None
    nb = finales[0]
    cam = mejor_camino(mapa, na, nb, vistos, len(colas), largo - ra - len(g0.sec[nb]))
    return g0.secuencia(cam)[len(g0.sec[na]) - ra:] if cam else None


def _podar(g, semillas):
    """Quita copias colapsadas que ya no tocan ningún nodo de una sola copia."""
    vivos, pila = set(semillas), list(semillas)
    if not semillas:
        return
    while pila:
        n = pila.pop()
        for x in g.suc[n] | g.pre[n]:
            if x not in vivos:
                vivos.add(x)
                pila.append(x)
    for n in list(g.sec):
        if n not in vivos:
            g.quitar(n)
