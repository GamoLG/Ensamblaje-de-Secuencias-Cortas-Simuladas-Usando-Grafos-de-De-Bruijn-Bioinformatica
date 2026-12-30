"""
PASO 2 de Verkko2 - Grafo genómico.

a) corrección de errores de las lecturas LA por espectro de k-mers
b) grafo de De Bruijn compactado (cada nodo es un unitig)
c) limpieza de puntas (tips) y burbujas causadas por errores
d) multiplexado: donde una lectura atraviesa por completo un nodo repetido, el
   nodo se duplica, como si k creciera solo en ese lugar. Primero con las
   lecturas LA y después con las ultralargas (UL).
"""
from collections import Counter, defaultdict

K_ANCLA = 31


# ---------------------------------------------------------------- corrección
def corregir_lecturas(lecturas, k=K_ANCLA, minimo=4):
    """Un k-mer visto menos de 'minimo' veces se considera error. Se prueba a
    cambiar su última base por la única que vuelve sólidos a los siguientes."""
    cuenta = Counter(r[i:i + k] for r in lecturas for i in range(len(r) - k + 1))
    solido = {km for km, c in cuenta.items() if c >= minimo}

    def pasada(r, inverso):
        s = list(r)
        ok = (lambda x: x[::-1] in solido) if inverso else (lambda x: x in solido)
        n, cambios = len(s), 0
        previo = ok("".join(s[:k]))
        for i in range(1, n - k + 1):
            actual = "".join(s[i:i + k])
            if ok(actual):
                previo = True
                continue
            if previo:
                mejor = []
                for b in "ACGT":
                    if b == s[i + k - 1]:
                        continue
                    cola = actual[:-1] + b + "".join(s[i + k:i + k + 10])
                    if all(ok(cola[j:j + k]) for j in range(len(cola) - k + 1)):
                        mejor.append(b)
                if len(mejor) == 1:
                    s[i + k - 1] = mejor[0]
                    cambios += 1
                    continue
            previo = False
        return "".join(s), cambios

    nuevas, total = [], 0
    for r in lecturas:
        if any(r[i:i + k] not in solido for i in range(len(r) - k + 1)):
            r, c1 = pasada(r, False)
            r, c2 = pasada(r[::-1], True)
            r = r[::-1]
            total += c1 + c2
        nuevas.append(r)
    return nuevas, total


# --------------------------------------------------------------------- grafo
class Grafo:
    """Grafo de unitigs. Dos nodos vecinos se solapan en k-1 bases."""

    def __init__(self, k):
        self.k = k
        self.sec, self.cob = {}, {}
        self.suc, self.pre = {}, {}
        self._id = 0

    def nuevo(self, sec, cob):
        self._id += 1
        n = self._id
        self.sec[n], self.cob[n] = sec, cob
        self.suc[n], self.pre[n] = set(), set()
        return n

    def unir(self, u, v):
        self.suc[u].add(v)
        self.pre[v].add(u)

    def quitar(self, n):
        for v in self.suc[n]:
            self.pre[v].discard(n)
        for u in self.pre[n]:
            self.suc[u].discard(n)
        for d in (self.sec, self.cob, self.suc, self.pre):
            del d[n]

    def copia(self):
        g = Grafo(self.k)
        g._id, g.sec, g.cob = self._id, dict(self.sec), dict(self.cob)
        g.suc = {n: set(v) for n, v in self.suc.items()}
        g.pre = {n: set(v) for n, v in self.pre.items()}
        return g

    def aristas(self):
        return [(u, v) for u, vs in self.suc.items() for v in vs]

    def secuencia(self, camino):
        s = self.sec[camino[0]]
        return s + "".join(self.sec[n][self.k - 1:] for n in camino[1:])

    def compactar(self):
        """Fusiona las cadenas sin bifurcaciones."""
        self._fusionar(solo_inicios=True)
        self._fusionar(solo_inicios=False)      # lo que queda son ciclos cerrados

    def _fusionar(self, solo_inicios):
        for n in list(self.sec):
            if n not in self.sec:
                continue
            if solo_inicios and len(self.pre[n]) == 1:
                p = next(iter(self.pre[n]))
                if len(self.suc[p]) == 1 and p != n:
                    continue
            cadena, visto = [n], {n}
            while len(self.suc[cadena[-1]]) == 1:
                v = next(iter(self.suc[cadena[-1]]))
                if v in visto or len(self.pre[v]) != 1:
                    break
                cadena.append(v)
                visto.add(v)
            if len(cadena) == 1:
                continue
            pesos = [len(self.sec[c]) - self.k + 1 for c in cadena]
            cob = sum(self.cob[c] * w for c, w in zip(cadena, pesos)) / sum(pesos)
            m = self.nuevo(self.secuencia(cadena), cob)
            entradas, salidas = list(self.pre[cadena[0]]), list(self.suc[cadena[-1]])
            for c in cadena:
                self.quitar(c)
            # si la cadena se cerraba sobre sí misma, el vecino es el nodo nuevo
            for u in entradas:
                self.unir(m if u in visto else u, m)
            for v in salidas:
                self.unir(m, m if v in visto else v)

    def quitar_puntas(self, largo_max, frac=0.3):
        """Quita ramas muertas cortas y con mucha menos cobertura que su vecina.
        Nunca elimina la última rama: podría ser un telómero (como en Verkko2)."""
        quitados = 0
        for n in list(self.sec):
            if n not in self.sec or len(self.sec[n]) > largo_max:
                continue
            for ent, sal in ((self.pre, self.suc), (self.suc, self.pre)):
                if not ent[n] and len(sal[n]) == 1:
                    rivales = [r for r in ent[next(iter(sal[n]))] if r != n]
                    if rivales and self.cob[n] < frac * max(self.cob[r] for r in rivales):
                        self.quitar(n)
                        quitados += 1
                        break
        if quitados:
            self.compactar()
        return quitados


    def quitar_burbujas(self, frac=0.05):
        """Quita ramas alternativas con menos del 5 % de la cobertura que tienen al
        lado, tanto antes como después: son errores repetidos por azar en zonas muy
        cubiertas. Una burbuja entre haplotipos ronda el 50 % y se conserva."""
        total = 0
        while True:
            quitados = 0
            for n in list(self.sec):
                pre, suc = self.pre[n] - {n}, self.suc[n] - {n}
                if not pre or not suc:
                    continue
                u, v = max(pre, key=self.cob.get), max(suc, key=self.cob.get)
                if len(self.suc[u]) > 1 and len(self.pre[v]) > 1 and \
                        self.cob[n] < frac * min(self.cob[u], self.cob[v]):
                    self.quitar(n)
                    quitados += 1
            if not quitados:
                return total
            total += quitados
            self.compactar()


def construir(lecturas, k, minimo=2):
    """Grafo de De Bruijn con k-mers sólidos, ya compactado en unitigs."""
    cuenta = Counter(r[i:i + k] for r in lecturas for i in range(len(r) - k + 1))
    kms = {km: c for km, c in cuenta.items() if c >= minimo}
    del cuenta
    sig = lambda x: [x[1:] + b for b in "ACGT" if x[1:] + b in kms]
    ant = lambda x: [b + x[:-1] for b in "ACGT" if b + x[:-1] in kms]
    g, usado, cabeza, cola = Grafo(k), set(), {}, {}

    def extender(ini):
        cad, x = [ini], ini
        usado.add(ini)
        while True:
            s = sig(x)
            if len(s) != 1 or s[0] in usado or len(ant(s[0])) != 1:
                break
            x = s[0]
            usado.add(x)
            cad.append(x)
        n = g.nuevo(cad[0] + "".join(c[-1] for c in cad[1:]), sum(kms[c] for c in cad) / len(cad))
        cabeza[cad[0]], cola[n] = n, cad[-1]

    for km in kms:                              # inicios de unitig
        a = ant(km)
        if len(a) != 1 or len(sig(a[0])) != 1:
            extender(km)
    for km in kms:                              # ciclos aislados
        if km not in usado:
            extender(km)
    for n, ult in cola.items():
        for s in sig(ult):
            g.unir(n, cabeza[s])
    return g


# --------------------------------------------- recorrido de lecturas y nudos
def indice_unico(g, k=K_ANCLA):
    """k-mer -> nodo, solo para k-mers que están una vez en todo el grafo."""
    idx = {}
    for n, s in g.sec.items():
        for i in range(len(s) - k + 1):
            km = s[i:i + k]
            idx[km] = n if km not in idx else None
    return {km: n for km, n in idx.items() if n is not None}


def recorrido_lectura(g, idx, lectura, paso, k=K_ANCLA):
    """Nodos que visita una lectura. Si entre dos anclas falta exactamente un
    nodo intermedio posible, se completa; si no se puede, se corta."""
    visitas = []
    for i in range(0, len(lectura) - k + 1, paso):
        n = idx.get(lectura[i:i + k])
        if n is not None and (not visitas or visitas[-1] != n):
            visitas.append(n)
    tramos, act = [], visitas[:1]
    for v in visitas[1:]:
        u = act[-1]
        if v in g.suc[u]:
            act.append(v)
            continue
        medio = g.suc[u] & g.pre[v]
        if len(medio) == 1:
            act += [next(iter(medio)), v]
        else:
            tramos.append(act)
            act = [v]
    tramos.append(act)
    return tramos


def desenredar(g, lecturas, paso, min_apoyo=3, razon=3, max_rondas=12):
    """Multiplexado. Para cada nodo con 2+ entradas y 2+ salidas se cuenta qué
    entrada continúa en qué salida; si el emparejamiento es claro y uno a uno,
    el nodo se duplica. Devuelve cuántos nodos se resolvieron."""
    total = 0
    for _ in range(max_rondas):
        idx = indice_unico(g)
        apoyo = defaultdict(Counter)
        for r in lecturas:
            for t in recorrido_lectura(g, idx, r, paso):
                for a, n, b in zip(t, t[1:], t[2:]):
                    apoyo[n][a, b] += 1
        tocado, hechos = set(), 0
        for n, trios in apoyo.items():
            ent, sal = g.pre[n], g.suc[n]
            if len(ent) < 2 or len(ent) != len(sal) or n in sal:
                continue
            if tocado & ({n} | ent | sal):
                continue                        # su vecindario cambió en esta ronda
            pares = []
            for a in ent:
                op = sorted(((trios[a, b], b) for b in sal), reverse=True)
                if op[0][0] >= min_apoyo and op[0][0] >= razon * op[1][0]:
                    pares.append((a, op[0][1]))
            if len(pares) != len(ent) or len({b for _, b in pares}) != len(sal):
                continue
            tocado |= {n} | ent | sal
            s, c = g.sec[n], g.cob[n] / len(pares)
            g.quitar(n)
            for a, b in pares:
                m = g.nuevo(s, c)
                g.unir(a, m)
                g.unir(m, b)
            hechos += 1
        if not hechos:
            break
        total += hechos
        g.compactar()
    return total


def cobertura_haploide(g):
    """Mediana de la cobertura ponderada por longitud: la de un solo haplotipo."""
    xs = sorted((c, len(g.sec[n])) for n, c in g.cob.items())
    mitad, acum = sum(l for _, l in xs) / 2, 0
    for c, l in xs:
        acum += l
        if acum >= mitad:
            return c


# -------------------------------------------------- puentes entre nodos únicos
def puentear(g, lecturas, exactas, min_nodo=500, min_apoyo=3, razon=3, k=K_ANCLA):
    """Resuelve repeticiones de cualquier forma, no solo nodos con N entradas y N salidas.

    Un nodo largo con cobertura normal aparece una vez en el genoma. Si varias lecturas
    salen de un nodo único u y el siguiente nodo único que tocan es v, entonces v va
    después de u, y lo que hay en medio es la copia correcta de la repetición.
      exactas=True   (LA corregidas) el tramo intermedio se copia de la propia lectura
      exactas=False  (UL, con errores) el tramo se toma de los nodos del grafo
    Devuelve cuántos puentes se tendieron."""
    cob, S = cobertura_haploide(g), g.k - 1
    unico = {n for n, s in g.sec.items()
             if len(s) >= min_nodo and 0.5 * cob < g.cob[n] < 1.5 * cob and n not in g.suc[n]}
    pos = {}
    for n, s in g.sec.items():
        for i in range(len(s) - k + 1):
            km = s[i:i + k]
            pos[km] = None if km in pos else (n, i)
    # cada lectura se resume en tramos: (nodo, primera ancla, última ancla, cuántas)
    paso, resumen = (5 if exactas else 2), []
    for r in lecturas:
        tramos = []
        for q in range(0, len(r) - k + 1, paso):
            a = pos.get(r[q:q + k])
            if a is None:
                continue
            n, p = a
            # mismo tramo: mismo nodo y misma diagonal (las UL tienen indels: se tolera algo)
            if tramos and tramos[-1][0] == n and abs((p - q) - (tramos[-1][2][0] - tramos[-1][2][1])) <= 50:
                tramos[-1][2] = (p, q)
                tramos[-1][3] += 1
            else:
                tramos.append([n, (p, q), (p, q), 1])
        # una coincidencia suelta por error de lectura no cuenta como visita a un nodo único
        tramos = [t for t in tramos if t[0] not in unico or t[3] >= 8]
        if len(tramos) > 1:
            resumen.append((r, tramos))
    del pos

    def votar():
        votos = defaultdict(Counter)             # (u, v) -> {(hueco, relleno): lecturas}
        medios = defaultdict(list)               # (u, v) -> trozos de lectura UL entre u y v
        for r, tramos in resumen:
            i = None
            for j, (v, (pv, qv), _, _) in enumerate(tramos):
                if v not in unico:
                    continue
                if i is not None:
                    u, _, (pu, qu), _ = tramos[i]
                    fin_u, ini_v = qu + len(g.sec[u]) - pu, qv - pv      # coordenadas en la lectura
                    h, relleno = ini_v - fin_u, None
                    if u == v and h < -S:        # sigue dentro del mismo nodo
                        i = j
                        continue
                    if exactas:
                        relleno = r[fin_u:ini_v] if h > 0 else ""
                    else:
                        medios[u, v].append(r[max(fin_u, 0):max(ini_v, 0)])
                    votos[u, v][h, relleno] += 1
                i = j
        return votos, medios

    # Un nodo con dos continuaciones bien apoyadas no era único, aunque su cobertura
    # lo pareciera: se pasa a repetición y se vuelve a votar.
    while True:
        votos, medios = votar()
        sale, entra = defaultdict(Counter), defaultdict(Counter)
        for (u, v), c in votos.items():
            sale[u][v] += sum(c.values())
            entra[v][u] += sum(c.values())
        falsos = {n for d in (sale, entra) for n, c in d.items() for t in [c.most_common(2)]
                  if len(t) > 1 and t[1][1] >= min_apoyo and t[0][1] < 5 * t[1][1]}
        if not falsos:
            break
        # uno por ronda y el más corto: un nodo repetido confunde a sus vecinos largos
        unico.discard(min(falsos, key=lambda n: (len(g.sec[n]), n)))

    def claro(c):
        t = c.most_common(2)
        return t[0][0] if t[0][1] >= min_apoyo and (len(t) == 1 or t[0][1] >= razon * t[1][1]) else None

    if not exactas:
        # ancla -> (nodo, posición) solo entre nodos repetidos
        rep = {}
        for n, sec in g.sec.items():
            if n not in unico:
                for i in range(len(sec) - k + 1):
                    km = sec[i:i + k]
                    rep[km] = None if km in rep else (n, i)

    puentes = 0
    for u in list(sale):
        v = claro(sale[u])
        if v is None or claro(entra[v]) != u:
            continue
        if exactas:
            (h, relleno), n = votos[u, v].most_common(1)[0]
            if n < min_apoyo or h < -S:
                continue
        else:
            hs = sorted(x[0] for x in votos[u, v].elements())
            r = _ruta_consenso(g, u, v, medios[u, v], rep, hs[len(hs) // 2], k)
            if r is None:
                continue
            h, relleno = r
        if g.suc[u] == {v} and g.pre[v] == {u} and h == -S:
            continue
        for x in list(g.suc[u]):                 # u y v dejan de tocar la repetición
            g.suc[u].discard(x); g.pre[x].discard(u)
        for x in list(g.pre[v]):
            g.pre[v].discard(x); g.suc[x].discard(v)
        if h == -S:
            g.unir(u, v)
        else:
            su, sv = g.sec[u], g.sec[v]
            medio = su[-S:] + relleno + sv[:S] if h >= 0 else su[-S:] + sv[-h:S]
            m = g.nuevo(medio, cob)
            g.unir(u, m)
            g.unir(m, v)
        puentes += 1
    # las copias colapsadas que ya no tocan ningún nodo único están dentro de los puentes
    vivos, pila = set(unico), list(unico)
    while pila:
        n = pila.pop()
        for x in g.suc[n] | g.pre[n]:
            if x not in vivos:
                vivos.add(x)
                pila.append(x)
    if unico:
        for n in list(g.sec):
            if n not in vivos:
                g.quitar(n)
    g.compactar()
    return puentes


def _ruta_consenso(g, u, v, trozos, rep, hueco, k):
    """Camino de u a v dentro de la repetición, por consenso de las lecturas UL.

    Cada ancla dice en qué nodo está la lectura y a qué distancia de u. En cada
    bifurcación se sigue el nodo que más lecturas vieron A ESA DISTANCIA; así se
    distingue la primera de la segunda pasada por un mismo nodo. Si no hay una
    opción clara, o la longitud no cuadra, no se tiende el puente."""
    vistos = defaultdict(list)                   # nodo -> distancias a u, una por lectura y pasada
    for t in trozos:
        previo = {}
        for q in range(0, len(t) - k + 1, 2):
            a = rep.get(t[q:q + k])
            if a:
                d = q - a[1]
                if abs(previo.get(a[0], -10 ** 9) - d) > 60:
                    vistos[a[0]].append(d)
                previo[a[0]] = d
    camino = caminar(g, u, v, vistos, len(trozos), hueco)
    if camino is None:
        return None
    s = g.secuencia(camino)
    h = len(s) - len(g.sec[u]) - len(g.sec[v])
    return h, s[len(g.sec[u]):len(g.sec[u]) + h] if h > 0 else ""


def caminar(g, u, v, vistos, n_lecturas, hueco):
    """Recorre el grafo de u a v guiado por 'vistos': nodo -> distancias a u."""
    S = g.k - 1

    def puntos(x, d):
        """Lecturas que vieron el nodo x comenzando a distancia d del final de u."""
        if x == v:
            return n_lecturas if abs(d - hueco) <= 40 + 0.03 * abs(hueco) else 0
        return sum(abs(e - d) <= 40 + 0.01 * abs(d) for e in vistos[x])

    camino, d = [u], -S                          # d: dónde empieza el siguiente nodo
    while d <= hueco + 40 + 0.03 * abs(hueco):
        op = sorted(g.suc[camino[-1]])
        if not op:
            return None
        nota = {x: puntos(x, d) for x in op}
        if len(op) > 1 and not any(nota.values()):   # nodos sin anclas propias: mirar uno más allá
            nota = {x: max((puntos(y, d + len(g.sec[x]) - S) for y in g.suc[x]), default=0) for x in op}
        op.sort(key=lambda x: -nota[x])
        if len(op) > 1 and (nota[op[0]] < 2 or nota[op[0]] < 2 * nota[op[1]]):
            return None
        x = op[0]
        camino.append(x)
        if x == v:
            break
        d += len(g.sec[x]) - S
    if camino[-1] != v or len(camino) < 2:
        return None
    h = len(g.secuencia(camino)) - len(g.sec[u]) - len(g.sec[v])
    return camino if abs(h - hueco) <= 40 + 0.03 * abs(hueco) else None
