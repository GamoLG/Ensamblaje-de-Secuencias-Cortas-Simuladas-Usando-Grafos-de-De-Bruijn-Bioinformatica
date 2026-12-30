"""
PARTE 1 - Lo comprometido en el plan de proyecto.

fragmento -> lecturas de 30 nt (solapamiento 21) -> k-mers (k = 21)
-> grafo de De Bruijn -> camino euleriano (Hierholzer propio) -> secuencia
"""
import math
import random
from collections import Counter, defaultdict

import networkx as nx
import numpy as np

LARGO, SOLAPE, K = 30, 21, 21


def ajustar_longitud(L, largo=LARGO, solape=SOLAPE):
    """Mayor longitud <= L que las lecturas cubren por completo: (L - 30) mod paso = 0,
    con paso = 30 - solapamiento (9 en el plan)."""
    paso = largo - solape
    return L - (L - largo) % paso


def tiene_repetidos(sec, k):
    """True si algún k-mer aparece más de una vez."""
    vistos = set()
    for i in range(len(sec) - k + 1):
        if sec[i:i + k] in vistos:
            return True
        vistos.add(sec[i:i + k])
    return False


def elegir_fragmento(genoma, L, inicio=0, k=K, solape=SOLAPE):
    """Primer fragmento de longitud ajustada, desde 'inicio', sin (k-1)-meros repetidos."""
    L = ajustar_longitud(L, solape=solape)
    if L < LARGO:
        raise ValueError(f"El fragmento debe medir al menos {LARGO} nt.")
    for i in range(inicio, len(genoma) - L + 1, 50):
        frag = genoma[i:i + L]
        if not tiene_repetidos(frag, k - 1):
            return frag, i
    raise ValueError("No hay un fragmento de esa longitud sin (k-1)-meros repetidos.")


def simular_lecturas(sec, largo=LARGO, solape=SOLAPE, copias=1, error=0.0, semilla=None):
    """Corta 'sec' en lecturas solapadas. Con 'copias' cada lectura se repite, y con 'error'
    (probabilidad por base) algunas letras se cambian, como en un secuenciador real."""
    paso = largo - solape
    lect = [sec[i:i + largo] for i in range(0, len(sec) - largo + 1, paso)] * copias
    if error > 0:
        rng = random.Random(semilla)
        lect = ["".join(rng.choice([x for x in "ACGT" if x != b]) if rng.random() < error else b
                        for b in l) for l in lect]
    return lect


def extraer_kmers(lecturas, k=K, minimo=1):
    """K-mers distintos vistos al menos 'minimo' veces. Se ordenan alfabéticamente para que
    el ensamblador no reciba ninguna pista sobre el orden original."""
    cuenta = Counter(l[i:i + k] for l in lecturas for i in range(len(l) - k + 1))
    return sorted(km for km, n in cuenta.items() if n >= minimo)


def construir_grafo(kmers):
    """Nodos = (k-1)-meros; aristas = k-meros."""
    G = nx.DiGraph()
    for km in kmers:
        G.add_edge(km[:-1], km[1:], kmer=km)
    return G


def analizar_balance(aristas):
    """aristas: iterable de (u, v). Devuelve (existe, inicio, mensaje)."""
    aristas = list(aristas)
    if not aristas:
        return False, None, "El grafo está vacío."
    dif, vecinos = defaultdict(int), defaultdict(set)
    for u, v in aristas:
        dif[u] += 1
        dif[v] -= 1
        vecinos[u].add(v)
        vecinos[v].add(u)
    # conexión débil: todas las aristas deben estar en una sola componente
    pila, visto = [aristas[0][0]], {aristas[0][0]}
    while pila:
        for w in vecinos[pila.pop()]:
            if w not in visto:
                visto.add(w)
                pila.append(w)
    if len(visto) != len(vecinos):
        return False, None, "No existe recorrido: el grafo tiene partes desconectadas."
    origen = [n for n, d in dif.items() if d == 1]
    destino = [n for n, d in dif.items() if d == -1]
    otros = [n for n, d in dif.items() if abs(d) > 1]
    if not origen and not destino and not otros:
        return True, aristas[0][0], "Todos los nodos están balanceados: hay ciclo euleriano."
    if len(origen) == 1 and len(destino) == 1 and not otros:
        return True, origen[0], "Un origen y un destino: hay camino euleriano."
    malos = len(origen) + len(destino) + len(otros)
    return False, None, f"No existe recorrido euleriano: {malos} nodos desbalanceados."


def hierholzer(aristas, inicio):
    """Algoritmo de Hierholzer iterativo, O(aristas). Admite aristas repetidas.

    Avanza mientras haya aristas sin usar; al quedarse sin salida, retrocede y
    va anotando los nodos. La lista invertida es el camino euleriano."""
    salidas = defaultdict(list)
    for u, v in aristas:
        salidas[u].append(v)
    pila, camino = [inicio], []
    while pila:
        u = pila[-1]
        if salidas[u]:
            pila.append(salidas[u].pop())
        else:
            camino.append(pila.pop())
    return camino[::-1]


def reconstruir(camino):
    """Primer nodo completo + última base de cada nodo siguiente."""
    return camino[0] + "".join(n[-1] for n in camino[1:])


def distancia_edicion(a, b):
    """Mínimo de letras que hay que cambiar, agregar o quitar para pasar de a a b (Levenshtein)."""
    if a == b:
        return 0
    x, y = (np.frombuffer(s.encode(), np.uint8) for s in (a, b))
    n = np.arange(len(y) + 1)
    fila = n.copy()
    for i, c in enumerate(x, 1):
        nueva = np.empty_like(fila)
        nueva[0] = i
        nueva[1:] = np.minimum(fila[1:] + 1, fila[:-1] + (y != c))
        fila = np.minimum.accumulate(nueva - n) + n          # agregar letras, de izquierda a derecha
    return int(fila[-1])


def similitud(original, ensamblada):
    """Fórmula del plan: bases iguales en la misma posición / longitud máxima x 100."""
    iguales = sum(a == b for a, b in zip(original, ensamblada))
    return 100 * iguales / max(len(original), len(ensamblada), 1)


def similitud_edicion(original, ensamblada):
    """Medida complementaria: 100 x (1 - distancia de edición / longitud máxima). A diferencia
    de la del plan, no castiga todo lo que sigue cuando la secuencia está desplazada."""
    m = max(len(original), len(ensamblada), 1)
    return 100 * (m - distancia_edicion(original, ensamblada)) / m


def texto_similitud(original, ensamblada, medida=similitud):
    """Porcentaje sin redondear hacia arriba: si difiere una sola letra, nunca dice 100."""
    if original == ensamblada:
        return "100 % (idénticas letra por letra)"
    return f"{math.floor(medida(original, ensamblada) * 1e4) / 1e4:.4f} %"


def camino_mas_largo(G):
    """Si no hay camino euleriano: el tramo sin bifurcaciones más largo (un contig)."""
    mejor, usado = [], set()
    simple = lambda n: G.in_degree(n) == 1 and G.out_degree(n) == 1
    for ini in [n for n in G if not simple(n)] + list(G):
        for sig in list(G.successors(ini)):
            if (ini, sig) in usado:
                continue
            cam = [ini, sig]
            usado.add((ini, sig))
            while simple(cam[-1]):
                x = next(iter(G.successors(cam[-1])))
                if (cam[-1], x) in usado:
                    break
                usado.add((cam[-1], x))
                cam.append(x)
            if len(cam) > len(mejor):
                mejor = cam
    return mejor


def ensamblar(fragmento, k=K, error=0.0, copias=1, semilla=None, solape=SOLAPE):
    """Ejecuta la Parte 1 completa y devuelve un diccionario con todo.

    Con varias copias se descartan los k-mers vistos muy pocas veces: casi siempre son
    errores de lectura, porque el mismo error rara vez se repite en el mismo lugar.

    Con lecturas perfectas hace falta solape >= k - 1: así dos lecturas seguidas comparten
    al menos un nodo. Con menos, se pierden k-mers en cada empalme y el grafo se parte."""
    lecturas = simular_lecturas(fragmento, solape=solape, copias=copias, error=error, semilla=semilla)
    minimo = 1 if copias < 3 or error <= 0 else max(2, math.ceil(0.3 * copias))
    kmers = extraer_kmers(lecturas, k, minimo)
    G = construir_grafo(kmers)
    ok, inicio, mensaje = analizar_balance(G.edges())
    camino = hierholzer(G.edges(), inicio) if ok else camino_mas_largo(G)
    sec = reconstruir(camino) if camino else ""
    return dict(original=fragmento, lecturas=lecturas, kmers=kmers, grafo=G, existe=ok, mensaje=mensaje,
                camino=camino, secuencia=sec, similitud=similitud(fragmento, sec),
                error=error, copias=copias, minimo=minimo, solape=solape)


def texto_recorrido(r):
    """El recorrido paso a paso: un nodo -> el siguiente."""
    c = r["camino"]
    titulo = "Recorrido Euleriano:" if r["existe"] else \
        "No hay camino euleriano. Recorrido del tramo más largo sin bifurcaciones:"
    return titulo + "\n\n" + "\n".join(f"{u} -> {v}" for u, v in zip(c, c[1:])) + "\n"


def demo_ambiguedad(genoma, k=K):
    """Por qué hacen falta datos de largo alcance (motivación de Verkko2).

    X-R-Y-R-Z-R-W y X-R-Z-R-Y-R-W tienen exactamente los mismos k-mers con la
    misma multiplicidad, así que ningún algoritmo euleriano puede distinguirlas."""
    X, Y, Z, W, R = (genoma[a:b] for a, b in
                     ((0, 60), (100, 150), (200, 270), (300, 360), (400, 440)))
    s1, s2 = X + R + Y + R + Z + R + W, X + R + Z + R + Y + R + W
    cuenta = lambda s: Counter(s[i:i + k] for i in range(len(s) - k + 1))
    c1, c2 = cuenta(s1), cuenta(s2)
    aristas = [(km[:-1], km[1:]) for km, n in sorted(c1.items()) for _ in range(n)]
    ok, inicio, _ = analizar_balance(aristas)
    rec = reconstruir(hierholzer(aristas, inicio)) if ok else ""
    return dict(s1=s1, s2=s2, mismos_kmers=c1 == c2, distintas=s1 != s2,
                reconstruida=rec, aristas=sorted(c1.items()))
