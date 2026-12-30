"""
PASO 4 de Verkko2 - Rutas por haplotipo y andamiaje.

a) rutas: idea de Rukki, seguir el grafo sin pisar nodos del otro haplotipo
b) andamios: unir rutas con los contactos Hi-C de sus extremos
"""
from collections import Counter, defaultdict

from .grafo import cobertura_haploide

VENTANA = 5000           # en Verkko2 son 5 Mb por extremo


def rutas_haplotipo(g, fase):
    """[(haplotipo, [nodos])]. Los nodos homocigotos entran en ambas rutas."""
    rutas, usado = [], set()
    cob = cobertura_haploide(g)

    def burbuja(a, b):
        return g.pre[a] == g.pre[b] and g.suc[a] == g.suc[b]

    def avanzar(n, h, vecinos):
        # se ignoran los restos de errores (poca cobertura) y los nudos tipo rDNA
        op = [v for v in sorted(vecinos[n]) if fase.get(v, h) == h and v != n
              and 0.25 * cob < g.cob[v] < 8 * cob]
        propios = [v for v in op if v in fase]
        if len(propios) == 1:
            return propios[0]
        if len(op) == 2 and not propios and burbuja(*op):
            return op[h - 1]                     # burbuja dudosa: una rama por haplotipo
        return op[0] if len(op) == 1 else None

    def lado(ini, h, vecinos, visto):
        cam, n = [], ini
        while True:
            n = avanzar(n, h, vecinos)
            if n is None or n in visto or (n in fase and n in usado):
                break
            visto.add(n)
            cam.append(n)
        # no terminar en una bifurcación ambigua
        while cam and cam[-1] not in fase and len(vecinos[cam[-1]]) > 1:
            cam.pop()
        return cam

    for n in sorted(fase, key=lambda x: -len(g.sec[x])):
        if n in usado:
            continue
        h, visto = fase[n], {n}
        der = lado(n, h, g.suc, visto)
        izq = lado(n, h, g.pre, visto)
        cam = izq[::-1] + [n] + der
        usado.update(x for x in cam if x in fase)
        rutas.append((h, cam))
    return rutas


def tiene_telomero(sec):
    """(inicio, fin): motivo CCCTAA al comienzo y TTAGGG al final."""
    return sec[:200].count("CCCTAA") >= 8, sec[-200:].count("TTAGGG") >= 8


def _cerca(g, a, b, saltos=4):
    """¿Se llega de a hasta b en pocos pasos por el grafo?"""
    frente, visto = {a}, {a}
    for _ in range(saltos):
        frente = {v for n in frente for v in g.suc[n]} - visto
        if b in frente:
            return True
        visto |= frente
    return False


def estimar_hueco(g, n_huecos):
    """Tamaño medio del arreglo repetido: bases del nudo x copias / cromosomas."""
    cob = cobertura_haploide(g)
    total = sum((len(g.sec[n]) - g.k + 1) * g.cob[n] / cob for n in g.sec if g.cob[n] > 8 * cob)
    return int(total / n_huecos) if n_huecos and total else 1000


def andamiar(g, rutas, alineados, min_razon=1.5, min_enlaces=5):
    """Une extremo final de i con extremo inicial de j si cada uno es la mejor
    opción del otro y gana al menos 1.5 veces a la segunda."""
    secs = [g.secuencia(c) for _, c in rutas]
    tel = [tiene_telomero(s) for s in secs]
    donde = defaultdict(list)                    # nodo -> [(ruta, desplazamiento)]
    for i, (_, cam) in enumerate(rutas):
        p = 0
        for n in cam:
            donde[n].append((i, p))
            p += len(g.sec[n]) - g.k + 1

    def extremos(lugares):
        """Rutas en cuyo final / inicio cae la lectura."""
        fin, ini = set(), set()
        for n, pos in lugares:
            for i, off in donde.get(n, ()):
                L = len(secs[i])
                v, x = min(VENTANA, L / 2), off + pos
                if x >= L - v:
                    fin.add(i)
                if x <= v:
                    ini.add(i)
        return fin, ini

    primario, secundario = Counter(), Counter()
    for la, lb, unicos in alineados:
        ea, eb = extremos(la), extremos(lb)
        w = 1 / (len(la) * len(lb))
        for (fin, _), (_, ini) in ((ea, eb), (eb, ea)):
            for i in fin:
                for j in ini:
                    if i == j or rutas[i][0] != rutas[j][0] or tel[i][1] or tel[j][0]:
                        continue
                    primario[i, j] += w
                    if unicos:
                        secundario[i, j] += 1
    for tabla in (primario, secundario):         # bonificación x3 si están cerca en el grafo
        for i, j in tabla:
            if _cerca(g, rutas[i][1][-1], rutas[j][1][0]):
                tabla[i, j] *= 3

    sig, ant = {}, {}

    def buscar(tabla):
        hubo = False
        for (i, j), w in sorted(tabla.items(), key=lambda t: -t[1]):
            if i in sig or j in ant or w < min_enlaces:
                continue
            rival = max((x for (a, b), x in tabla.items() if (a == i) != (b == j)
                         and a not in sig and b not in ant), default=0)
            x = i                                # evita cerrar un ciclo
            while x in ant:
                x = ant[x]
            if w >= min_razon * rival and x != j:
                sig[i], ant[j] = j, i
                hubo = True
        return hubo

    while buscar(primario) or buscar(secundario):
        pass
    hueco = estimar_hueco(g, len(sig))
    andamios = []
    for i in range(len(rutas)):
        if i in ant:
            continue
        cadena = [i]
        while cadena[-1] in sig:
            cadena.append(sig[cadena[-1]])
        andamios.append(dict(hap=rutas[i][0], rutas=cadena,
                             sec=("N" * hueco).join(secs[c] for c in cadena)))
    andamios.sort(key=lambda a: -len(a["sec"]))
    return dict(andamios=andamios, enlaces=dict(primario), uniones=sorted(sig.items()),
                hueco=hueco, contigs=secs)
