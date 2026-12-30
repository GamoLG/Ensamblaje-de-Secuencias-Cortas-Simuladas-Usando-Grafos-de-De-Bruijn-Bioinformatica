"""
Evaluación contra el genoma simulado. El ensamblador nunca usa esta información.
Métricas de los dos artículos: N50, NG50, T2T, QV, completitud, error de Hamming,
cambios de haplotipo (switch) y uniones erróneas entre cromosomas.
"""
import math
from collections import Counter

from .andamiaje import tiene_telomero

K = 31


def kmers(s, k=K):
    return [s[i:i + k] for i in range(len(s) - k + 1)]


def ng50(longitudes, total):
    """Longitud tal que las piezas de ese tamaño o mayores suman la mitad de 'total'.
    Con el total del ensamblaje es N50; con el del genoma real, NG50."""
    acum = 0
    for l in sorted(longitudes, reverse=True):
        acum += l
        if acum >= total / 2:
            return l
    return 0


class Verdad:
    def __init__(self, verdad):
        self.total = sum(map(len, verdad.values()))
        self.n = len(verdad)
        por_mol = {n: set(kmers(s)) for n, s in verdad.items()}
        cuenta = Counter(km for c in por_mol.values() for km in c)
        self.todos = set(cuenta)
        # marcadores: k-mers que existen en una sola molécula
        self.marca = {km: n for n, c in por_mol.items() for km in c if cuenta[km] == 1}

    def marcas(self, sec):
        return [self.marca[km] for km in kmers(sec) if km in self.marca]


def evaluar(secs, v):
    """secs: secuencias de una etapa del ensamblaje (contigs o andamios)."""
    t2t = sin_huecos = malos = marcas = cambios = mezclas = err = total = 0
    vistos = set()
    detalle = []
    for s in secs:
        ks = [km for km in kmers(s) if "N" not in km]
        total += len(ks)
        err += sum(km not in v.todos for km in ks)
        vistos.update(ks)
        m = v.marcas(s)
        c = Counter(m)
        dueno = c.most_common(1)[0][0] if c else None
        # solo cuenta como mezcla si el otro cromosoma aporta más del 2 % de marcadores
        cr = Counter(x[0] for x in m)
        mezcla = len(cr) > 1 and min(cr.values()) > 0.02 * len(m)
        mezclas += mezcla
        malos += len(m) - (c[dueno] if c else 0)
        marcas += len(m)
        cambios += sum(a != b for a, b in zip(m, m[1:]))
        ini, fin = tiene_telomero(s)
        es = ini and fin and not mezcla
        t2t += es
        sin_huecos += es and "N" not in s
        detalle.append(dict(largo=len(s), origen=dueno, pureza=c[dueno] / len(m) if m else None,
                            t2t=es, huecos="N" in s))
    p = 1 - (1 - err / total) ** (1 / K) if total else 1
    largos = [len(s) for s in secs]
    return dict(piezas=len(secs), n50=ng50(largos, sum(largos)), mayor=max(largos, default=0),
                ng50=ng50(largos, v.total), t2t=t2t,
                t2t_sin_huecos=sin_huecos, qv=math.inf if p <= 0 else -10 * math.log10(p),
                completitud=100 * len(vistos & v.todos) / len(v.todos),
                hamming=100 * malos / marcas if marcas else 0.0,
                cambios=cambios, mezclas=mezclas, moleculas=v.n, detalle=detalle)
