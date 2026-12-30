"""Figuras interactivas (Plotly) y reporte HTML."""
import html
import math
import os
import webbrowser

import networkx as nx
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from . import euler

H1, H2, HOM, REP = "#257de0", "#f47230", "#00b894", "#f2a600"
TINTA, SUAVE, REJILLA, ROJO = "#1f2328", "#667080", "#e3e6ea", "#c8323a"
COLOR = {1: H1, 2: H2}
SALIDA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resultados")


def _estilo(fig, titulo, alto, ejes=False):
    fig.update_layout(title=dict(text=titulo, x=0.01, font=dict(size=17)), height=alto,
                      font=dict(family="Segoe UI, Arial, sans-serif", size=13, color=TINTA),
                      plot_bgcolor="white", paper_bgcolor="white",
                      margin=dict(l=60, r=30, t=80, b=50),
                      legend=dict(orientation="h", y=-0.08, x=0))
    if not ejes:
        fig.update_xaxes(visible=False)
        fig.update_yaxes(visible=False)
    return fig


# ------------------------------------------------------------------- Parte 1
FONDO, NODO, NODO2, INICIO, FIN = "#e5ecf6", "#a5d5e5", "#f2a600", "#0a9b6c", ROJO


def _tramos(G):
    """Cadenas sin bifurcaciones que, juntas, contienen todas las aristas."""
    simple = lambda n: G.in_degree(n) == 1 and G.out_degree(n) == 1
    usado, out = set(), []
    for ini in [n for n in G if not simple(n)] + list(G):
        for s in G.successors(ini):
            if (ini, s) in usado:
                continue
            usado.add((ini, s))
            t = [ini, s]
            while simple(t[-1]):
                x = next(iter(G.successors(t[-1])))
                if (t[-1], x) in usado:
                    break
                usado.add((t[-1], x))
                t.append(x)
            out.append(t)
    return out


def _fuerzas(H, semilla, vueltas=60):
    """Fruchterman-Reingold: repulsión d0²/d entre todos y atracción d²/d0 en cada arista,
    con un paso máximo que se va enfriando."""
    nodos = list(H)
    n = len(nodos)
    ind = {x: i for i, x in enumerate(nodos)}
    A = np.zeros((n, n), np.float32)
    for u, v in H.edges():
        A[ind[u], ind[v]] = A[ind[v], ind[u]] = 1
    p = np.random.default_rng(semilla).random((n, 2))
    d0, paso = 1.6 / math.sqrt(max(n, 1)), 0.1
    for _ in range(vueltas):
        dif = p[:, None] - p[None]
        d = np.maximum(np.sqrt((dif ** 2).sum(-1)), 0.01)
        mov = (dif * (d0 * d0 / d ** 2 - A * d / d0)[..., None]).sum(1)
        p = p + mov * (paso / np.maximum(np.sqrt((mov ** 2).sum(1)), 0.01))[:, None]
        paso -= 0.1 / (vueltas + 1)
    return {x: (float(p[i, 0]), float(p[i, 1])) for i, x in enumerate(nodos)}


def _posiciones(G, puntos=300, semilla=4):
    """Disposición por fuerzas (Fruchterman-Reingold): los nodos se repelen y las aristas
    los atraen, así el dibujo toma forma de red. En grafos grandes se calcula con unos
    cientos de nodos guía y los demás se colocan sobre la curva que pasa por ellos."""
    tramos, m = _tramos(G), max(1, math.ceil(G.number_of_nodes() / puntos))
    H, guias = nx.Graph(), []
    for t in tramos:
        i = sorted({*range(0, len(t) - 1, m), len(t) - 1})
        guias.append(i)
        nx.add_path(H, [t[j] for j in i])
    p = _fuerzas(H, semilla)
    pos = dict(p)
    for t, g in zip(tramos, guias):
        q = [p[t[j]] for j in g]
        for a in range(len(g) - 1):                           # curva de Catmull-Rom entre guías
            p0, p1, p2, p3 = q[max(a - 1, 0)], q[a], q[a + 1], q[min(a + 2, len(q) - 1)]
            for j in range(g[a] + 1, g[a + 1]):
                u = (j - g[a]) / (g[a + 1] - g[a])
                pos[t[j]] = tuple(0.5 * (2 * B + (C - A) * u + (2 * A - 5 * B + 4 * C - D) * u * u
                                         + (3 * B - A - 3 * C + D) * u ** 3)
                                  for A, B, C, D in zip(p0, p1, p2, p3))
    return {n: (round(x, 4), round(y, 4)) for n, (x, y) in pos.items()}


def _capas_grafo(G, pos, tenue=False):
    """Aristas con flecha y nodos. Los nodos donde el grafo se bifurca van en otro color."""
    x, y, tam = [], [], []
    for u, v in G.edges():
        x += [pos[u][0], pos[v][0], None]
        y += [pos[u][1], pos[v][1], None]
        tam += [0, 8, 0]
    t0 = 12 if len(G) <= 600 else 8 if len(G) <= 2000 else 5
    cruce = [G.in_degree(n) > 1 or G.out_degree(n) > 1 for n in G]
    return [
        go.Scatter(x=x, y=y, mode="lines+markers", hoverinfo="skip",
                   line=dict(color="#c3cbd6" if tenue else "#7d8794", width=1),
                   marker=dict(symbol="arrow", size=tam, angleref="previous", standoff=5, opacity=1,
                               color="#c3cbd6" if tenue else "#7d8794")),
        go.Scatter(x=[pos[n][0] for n in G], y=[pos[n][1] for n in G], mode="markers",
                   marker=dict(opacity=1, size=[t0 + 3 if c else t0 for c in cruce], color=[NODO2 if c else NODO for c in cruce],
                               line=dict(color="white", width=1)),
                   text=list(G), textposition="top center", textfont=dict(size=9, color="#2a3f5f"),
                   customdata=[[G.in_degree(n), G.out_degree(n)] for n in G],
                   hovertemplate="%{text}<br>entradas %{customdata[0]}, salidas %{customdata[1]}<extra></extra>")]


def _extremos_camino(cam, pos):
    return go.Scatter(x=[pos[cam[0]][0], pos[cam[-1]][0]], y=[pos[cam[0]][1], pos[cam[-1]][1]],
                      mode="markers+text", text=["<b>INICIO</b>", "<b>FIN</b>"], textposition="bottom center",
                      textfont=dict(size=13, color=TINTA), marker=dict(size=19, color=[INICIO, FIN],
                      line=dict(color="white", width=2)), hovertext=[cam[0], cam[-1]], hoverinfo="text")


def fig_grafo(r):
    """Grafo en forma de red, con la secuencia de cada nodo. Rueda del ratón: acercar."""
    G = r["grafo"]
    pos = _posiciones(G)
    fig = go.Figure(_capas_grafo(G, pos) + ([_extremos_camino(r["camino"], pos)] if r["camino"] else []))
    con = G.number_of_nodes() <= 1500                         # con más, los rótulos vuelven lento el navegador
    fig.data[1].mode = "markers+text" if con else "markers"
    boton = lambda t, modo: dict(label=t, method="restyle", args=[{"mode": modo}, [1]])
    fig.update_layout(showlegend=False, dragmode="pan", updatemenus=[dict(
        type="buttons", direction="left", x=1, xanchor="right", y=1.01, yanchor="bottom", active=0 if con else 1,
        buttons=[boton("Con secuencias", "markers+text"), boton("Solo nodos", "markers")])])
    cruces = sum(G.in_degree(n) > 1 or G.out_degree(n) > 1 for n in G)
    k = len(r["kmers"][0])
    _estilo(fig, f"Grafo de De Bruijn: {G.number_of_nodes()} nodos de {k - 1} nt, {G.number_of_edges()} aristas "
                 f"(k-mers de {k} nt), {cruces} {'bifurcación' if cruces == 1 else 'bifurcaciones'}", 820)
    fig.update_layout(plot_bgcolor=FONDO, margin=dict(l=20, r=20, t=90, b=20))
    return fig


def fig_recorrido(r, max_cuadros=120):
    """Animación del camino sobre el mismo dibujo del grafo."""
    G, cam, sec = r["grafo"], r["camino"], r["secuencia"]
    pos = _posiciones(G)
    xs, ys = [pos[n][0] for n in cam], [pos[n][1] for n in cam]
    paso = max(1, math.ceil(len(cam) / (max_cuadros if len(cam) < 2000 else 60)))
    cortes = sorted({1, len(cam), *range(1, len(cam) + 1, paso)})
    que = "Recorrido euleriano (Hierholzer)" if r["existe"] else "No hay camino euleriano; tramo más largo"

    def titulo(i):
        nodo = f"{cam[i - 2]} → {cam[i - 1]}" if i > 1 else cam[0]
        cola = sec[:len(cam[0]) + i - 1][-70:]
        return (f"{que}: arista {i - 1} de {len(cam) - 1}<br><span style='font-family:monospace;font-size:13px'>"
                f"{nodo}<br>secuencia: ...{cola}</span>")

    def capas(i):
        return [go.Scatter(x=xs[:i], y=ys[:i]), go.Scatter(x=[xs[i - 1]], y=[ys[i - 1]])]
    fig = go.Figure(_capas_grafo(G, pos, tenue=True) + [
        _extremos_camino(cam, pos),
        go.Scatter(x=xs[:1], y=ys[:1], mode="lines", line=dict(color=H2, width=4), hoverinfo="skip"),
        go.Scatter(x=xs[:1], y=ys[:1], mode="markers", marker=dict(size=20, color=H2,
                   line=dict(color="white", width=2)), hoverinfo="skip")])
    fig.frames = [go.Frame(data=capas(i), traces=[3, 4], name=str(i - 1),
                           layout=dict(title=dict(text=titulo(i)))) for i in cortes]
    op = lambda ms: dict(frame=dict(duration=ms, redraw=True), fromcurrent=True, transition=dict(duration=0))
    fig.update_layout(showlegend=False, dragmode="pan", updatemenus=[dict(
        type="buttons", direction="left", x=0, y=-0.02, xanchor="left", yanchor="top", buttons=[
            dict(label="Reproducir", method="animate", args=[None, op(90)]),
            dict(label="Pausa", method="animate", args=[[None], dict(op(0), mode="immediate")])])],
        sliders=[dict(x=0.22, len=0.76, y=-0.02, currentvalue=dict(prefix="Aristas recorridas: "),
                      steps=[dict(label=f.name, method="animate",
                                  args=[[f.name], dict(op(0), mode="immediate")]) for f in fig.frames])])
    _estilo(fig, titulo(1), 820)
    fig.update_layout(plot_bgcolor=FONDO, margin=dict(l=20, r=20, b=110, t=115))
    return fig


def fig_ambiguedad():
    """Dos órdenes de bloques con exactamente los mismos k-mers."""
    bloques = dict(X=(60, "#8a94a3"), R=(40, REP), Y=(50, H1), Z=(70, H2), W=(60, "#8a94a3"))
    fig = go.Figure()
    for fila, orden in (("Secuencia 1", "XRYRZRW"), ("Secuencia 2", "XRZRYRW")):
        x = 0
        for b in orden:
            L, c = bloques[b]
            fig.add_bar(y=[fila], x=[L], base=x, orientation="h", width=0.5, text=b, textposition="inside",
                        insidetextanchor="middle", textangle=0, marker=dict(color=c, line=dict(color="white", width=2)),
                        hovertemplate=f"bloque {b}, {L} nt<extra></extra>", showlegend=False)
            x += L
    fig.update_layout(barmode="overlay")
    _estilo(fig, "Con la repetición R (40 nt > k), las dos secuencias tienen los mismos k-mers", 260, True)
    fig.update_xaxes(title="posición (nt)", gridcolor=REJILLA)
    fig.update_yaxes(autorange="reversed")
    return fig


# ------------------------------------------------------------------- Parte 2
class _Mapa:
    """Ubica nodos en el genoma simulado. Se usa solo para dibujar y rotular."""
    FILA = {"A_h1": 5, "A_h2": 4, "B_h1": 2, "B_h2": 1}

    def __init__(self, datos):
        self.v = datos.verdad
        self.arr = {n: next((a, b) for t, a, b in reg if t == "rDNA") for n, reg in datos.regiones.items()}
        self.ancho = max(b - a for a, b in self.arr.values())

    def x(self, n, p):
        a, b = self.arr[n]
        return p if p <= b else p + self.ancho - (b - a)   # alinea los arreglos de distinto largo

    def ubicar(self, sec):
        """(x0, x1, y, moléculas) o None si es parte del nudo de rDNA o un error."""
        sitios = []
        for n, s in self.v.items():
            p = s.find(sec)
            if p < 0:
                continue
            if s.find(sec, p + 1) >= 0:
                return None
            sitios.append((n, p))
        if not sitios:
            return None
        x0 = sum(self.x(n, p) for n, p in sitios) / len(sitios)
        x1 = sum(self.x(n, p + len(sec)) for n, p in sitios) / len(sitios)
        return x0, x1, sum(self.FILA[n] for n, _ in sitios) / len(sitios), [n for n, _ in sitios]


def fig_etapas_grafo(r):
    """El mismo grafo antes y después de usar cada tipo de lectura."""
    mapa, k = _Mapa(r["datos"]), r["cfg"].k
    etapas = [("g_ini", f"Grafo inicial, k = {k}"), ("g_la", "Tras multiplexar con lecturas LA"),
              ("g_ul", "Tras multiplexar con lecturas UL")]
    fig = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=0.06,
                        subplot_titles=[f"{t}: {len(r[g].sec)} nodos" for g, t in etapas])
    nudo = sum(next(iter(mapa.arr.values()))) / 2, 3
    grupos = [("Un solo haplotipo", H1), ("Compartido entre haplotipos", HOM), ("Repetición entre cromosomas", REP)]
    for fila, (clave, _) in enumerate(etapas, 1):
        g = r[clave]
        lug = {n: mapa.ubicar(s) for n, s in g.sec.items()}
        x, y = [], []
        for u, v in g.aristas():
            a = (lug[u][1], lug[u][2]) if lug[u] else nudo
            b = (lug[v][0], lug[v][2]) if lug[v] else nudo
            if a != b:
                x += [a[0], b[0], None]
                y += [a[1], b[1], None]
        fig.add_scatter(x=x, y=y, mode="lines", line=dict(color="#aeb6c0", width=1), hoverinfo="skip",
                        showlegend=False, row=fila, col=1)
        for i, (nombre, color) in enumerate(grupos):
            x, y, t = [], [], []
            for n, l in lug.items():
                if l and (0 if len(l[3]) == 1 else 1 if len({m[0] for m in l[3]}) == 1 else 2) == i:
                    x += [l[0], l[1], None]
                    y += [l[2]] * 2 + [None]
                    t += [f"nodo {n}: {len(g.sec[n]):,} nt, cobertura {g.cob[n]:.0f}x"] * 2 + [""]
            fig.add_scatter(x=x, y=y, mode="lines", line=dict(color=color, width=7), name=nombre, text=t,
                            legendgroup=nombre, showlegend=fila == 1,
                            hovertemplate="%{text}<extra></extra>", row=fila, col=1)
        nn = [n for n, l in lug.items() if l is None]
        fig.add_scatter(x=[nudo[0]], y=[nudo[1]], mode="markers+text", text=["rDNA"], textposition="middle right",
                        marker=dict(size=20, color="white", line=dict(color=ROJO, width=4)), name="Nudo de rDNA",
                        legendgroup="n", showlegend=fila == 1,
                        hovertemplate=f"nudo de rDNA: {len(nn)} nodos<extra></extra>", row=fila, col=1)
    _estilo(fig, "Paso 2. Las lecturas más largas van desenredando el grafo", 900, True)
    fig.update_yaxes(tickvals=[4.5, 1.5], ticktext=["chrA", "chrB"], range=[0.3, 5.7], showgrid=False, zeroline=False)
    fig.update_xaxes(gridcolor=REJILLA, zeroline=False)
    fig.update_xaxes(title="posición en el genoma simulado (nt), solo para dibujar", row=3, col=1)
    fig.update_layout(legend=dict(y=-0.09))
    return fig


def _rotulos(r):
    """Nombre legible de cada nodo grande según su origen real."""
    mapa, g, f = _Mapa(r["datos"]), r["g_ul"], r["faseo"]
    lug = {n: mapa.ubicar(g.sec[n]) for n in f["grandes"]}
    orden = sorted(f["grandes"], key=lambda n: (f["fase"][n], lug[n][3][0] if lug[n] else "", lug[n][0] if lug[n] else 0))
    cont, rot = {}, {}
    for n in orden:
        m = lug[n][3][0] if lug[n] else "?"
        cont[m] = cont.get(m, 0) + 1
        rot[n] = f"{m}.{cont[m]}"
    return orden, rot


def fig_faseo(r):
    """Grafo Hi-C cortado en dos haplotipos por Kernighan-Lin."""
    f = r["faseo"]
    orden, rot = _rotulos(r)
    pos = {}
    for h, x in ((1, 0), (2, 3)):
        ns = [n for n in orden if f["fase"][n] == h]
        for i, n in enumerate(ns):
            a = math.pi * (0.5 + 2 * i / max(len(ns), 1)) * (1 if h == 1 else -1) + (math.pi if h == 2 else 0)
            pos[n] = (x + math.cos(a), math.sin(a))
    fig = go.Figure()
    tope = max((w for w in f["peso"].values() if w > 0), default=1)
    vistos = set()
    for e, w in sorted(f["peso"].items(), key=lambda t: t[1]):
        a, b = sorted(e)
        if w < 0:
            grupo, est = "Homólogos (penalizados)", dict(color=ROJO, width=1.5, dash="dot")
        elif f["fase"][a] == f["fase"][b]:
            grupo, est = "Contactos dentro del haplotipo", dict(color=COLOR[f["fase"][a]], width=1 + 9 * w / tope)
        else:
            grupo, est = "Contactos cortados", dict(color="#aeb6c0", width=1 + 9 * w / tope)
        n = f["contactos"].get(e, 0)
        fig.add_scatter(x=[pos[a][0], (pos[a][0] + pos[b][0]) / 2, pos[b][0]],
                        y=[pos[a][1], (pos[a][1] + pos[b][1]) / 2, pos[b][1]], mode="lines", line=est,
                        name=grupo, legendgroup=grupo, showlegend=grupo not in vistos,
                        hovertemplate=f"{rot[a]} con {rot[b]}: {n} contactos<extra></extra>")
        vistos.add(grupo)
    for h in (1, 2):
        ns = [n for n in pos if f["fase"][n] == h]
        fig.add_scatter(x=[pos[n][0] for n in ns], y=[pos[n][1] for n in ns], mode="markers+text",
                        text=[rot[n] for n in ns],
                        textposition=["top center" if pos[n][1] >= 0 else "bottom center" for n in ns],
                        marker=dict(size=26, color=COLOR[h], line=dict(color="white", width=2)),
                        name=f"Haplotipo {h}",
                        customdata=[len(r["g_ul"].sec[n]) for n in ns],
                        hovertemplate="%{text}: %{customdata:,} nt<extra></extra>")
    fig.add_vline(x=1.5, line=dict(color=SUAVE, dash="dash"))
    _estilo(fig, "Paso 3. Kernighan-Lin separa los haplotipos (rótulo = origen real del nodo)", 560)
    fig.update_yaxes(range=[-1.5, 1.5])
    return fig


def fig_contactos(r):
    f = r["faseo"]
    orden, rot = _rotulos(r)
    z = [[f["contactos"].get(frozenset((a, b)), 0) if a != b else None for b in orden] for a in orden]
    nombres = [rot[n] for n in orden]
    fig = go.Figure(go.Heatmap(z=z, x=nombres, y=nombres, xgap=2, ygap=2, texttemplate="%{z}",
                               colorscale=[[0, "#eef5fe"], [0.35, "#84b9f3"], [1, "#1757ac"]],
                               colorbar=dict(title="pares"),
                               hovertemplate="%{y} con %{x}: %{z} pares<extra></extra>"))
    _estilo(fig, "Contactos Hi-C entre nodos, ordenados por haplotipo asignado", 560, True)
    fig.update_yaxes(autorange="reversed", showgrid=False)
    fig.update_xaxes(showgrid=False)
    fig.update_layout(margin=dict(l=80))
    return fig


def fig_andamios(r):
    a, det = r["andamiaje"], r["metricas"]["+ Andamiaje con Hi-C"]["detalle"]
    fig, vistos = go.Figure(), set()
    nombres = [n for n, _ in r["final"]]
    for nombre, an, d in zip(nombres, a["andamios"], det):
        x = 0
        for i, c in enumerate(an["rutas"]):
            if i:
                fig.add_bar(y=[nombre], x=[a["hueco"]], base=x, orientation="h", width=0.45, name="Hueco (rDNA)",
                            legendgroup="N", showlegend="N" not in vistos,
                            marker=dict(color="white", line=dict(color=SUAVE, width=1),
                                        pattern=dict(shape="/", fgcolor=SUAVE)),
                            hovertemplate=f"hueco estimado: {a['hueco']:,} nt<extra></extra>")
                vistos.add("N")
                x += a["hueco"]
            L, h = len(a["contigs"][c]), an["hap"]
            fig.add_bar(y=[nombre], x=[L], base=x, orientation="h", width=0.45, name=f"Haplotipo {h}",
                        legendgroup=str(h), showlegend=h not in vistos,
                        marker=dict(color=COLOR[h], line=dict(color="white", width=2)),
                        hovertemplate=f"ruta de {L:,} nt<extra></extra>")
            vistos.add(h)
            x += L
        if d["t2t"]:
            fig.add_scatter(x=[0, x], y=[nombre] * 2, mode="markers", marker=dict(size=17, color=TINTA),
                            name="Telómero", legendgroup="t", showlegend="t" not in vistos,
                            hovertemplate="telómero<extra></extra>")
            vistos.add("t")
    fig.update_layout(barmode="overlay")
    _estilo(fig, "Paso 4. Andamios finales: Hi-C une las rutas a través del rDNA", 130 + 75 * len(nombres), True)
    fig.update_xaxes(title="longitud (nt)", gridcolor=REJILLA, zeroline=False)
    fig.update_yaxes(autorange="reversed")
    fig.update_layout(margin=dict(l=170, b=90), legend=dict(y=-0.3))
    return fig


def fig_comparacion(r):
    m = r["metricas"]
    et = list(m)
    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, horizontal_spacing=0.06,
                        subplot_titles=["N50 (nt)", "Cromosomas de telómero a telómero"])
    for col, vals, txt in ((1, [m[e]["n50"] for e in et], [f"{m[e]['n50']:,}" for e in et]),
                           (2, [m[e]["t2t"] for e in et], [f"{m[e]['t2t']} de {m[e]['moleculas']}" for e in et])):
        fig.add_bar(y=et, x=vals, text=txt, textposition="outside", orientation="h", width=0.5, cliponaxis=False,
                    marker_color=H1, hovertemplate="%{y}: %{text}<extra></extra>", row=1, col=col)
        fig.update_xaxes(range=[0, max(max(vals), 1) * 1.25], showticklabels=False, row=1, col=col)
    _estilo(fig, "Qué aporta cada tipo de dato", 380, True)
    fig.update_yaxes(autorange="reversed")
    fig.update_layout(showlegend=False, margin=dict(l=190))
    return fig


def fig_barrido(exp):
    """T2T y error de Hamming según la cantidad de pares Hi-C."""
    b = exp["barrido_hic"]
    x = [f"{p['pares']:,}" for p in b]
    fig = make_subplots(rows=1, cols=2, horizontal_spacing=0.12, subplot_titles=[
        "Cromosomas T2T correctos (de 4, media)", "Error de Hamming (%, media)"])
    for col, k, fmt in ((1, "t2t_correctos", ".1f"), (2, "hamming", ".1f")):
        fig.add_bar(x=x, y=[p[k] for p in b], text=[format(p[k], fmt) for p in b], textposition="outside",
                    width=0.5, marker_color=H1, cliponaxis=False,
                    hovertemplate="%{x} pares: %{text}<extra></extra>", row=1, col=col)
        fig.update_yaxes(range=[0, max(max(p[k] for p in b), 1) * 1.2], gridcolor=REJILLA, row=1, col=col)
    _estilo(fig, f"¿Cuántos datos Hi-C hacen falta? ({exp['n_barrido']} genomas por punto)", 380, True)
    fig.update_xaxes(title="pares Hi-C", type="category")
    fig.update_layout(showlegend=False)
    return fig


# --------------------------------------------------------- genoma completo
def fig_completo(r):
    """Cada fila es una etapa; cada bloque, un contig colocado en el genoma real."""
    L, fig = len(r["genoma"]), go.Figure()
    filas = []
    for e, m in r["metricas"].items():
        fila = f"{e}<br>{m['piezas']:,} {'pieza' if m['piezas'] == 1 else 'piezas'}"
        filas.append(fila)
        bloques = []
        orden = sorted((d for d in m["detalle"] if d["exacto"]), key=lambda d: d["pos"])
        for i, d in enumerate(orden):            # un contig que cruza el origen se dibuja en dos partes
            a, b = d["pos"], d["pos"] + d["largo"]
            bloques += [(a, min(b, L), d["largo"], i)] + ([(0, min(b - L, L), d["largo"], i)] if b > L else [])
        borde = 1 if 3 < len(bloques) < 200 else 0
        fig.add_bar(y=[fila] * len(bloques), x=[b - a for a, b, _, _ in bloques], base=[a for a, *_ in bloques],
                    orientation="h", width=0.5, showlegend=False,
                    marker=dict(color=[(H1, "#84b9f3")[i % 2] for *_, i in bloques],
                                line=dict(color="white", width=borde)),
                    customdata=[t for _, _, t, _ in bloques],
                    hovertemplate="contig de %{customdata:,} nt<br>desde %{base:,}<extra></extra>")
    fig.update_layout(barmode="overlay")
    _estilo(fig, f"Genoma completo de {L:,} nt: cada cambio de tono es otra pieza", 380, True)
    fig.update_xaxes(title="posición en el genoma real (nt)", range=[0, L], gridcolor=REJILLA, zeroline=False)
    fig.update_yaxes(categoryorder="array", categoryarray=filas[::-1])
    fig.update_layout(margin=dict(l=190))
    return fig


# ------------------------------------------------ genoma completo diploide
def _colocar(sec, verdad):
    """[(molécula, inicio)] donde la pieza coincide exactamente. Solo para dibujar."""
    inv = sec.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    out = []
    for n, t in verdad.items():
        p = t.find(sec)
        p = t.find(inv) if p < 0 else p
        if p >= 0:
            out.append((n, p))
    return out


def fig_cromosomas(r):
    """Cada fila es un cromosoma real; los bloques son las piezas ensambladas."""
    T, reg = r["verdad"].sec, r["regiones"]
    filas = list(T)
    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, horizontal_spacing=0.03,
                        subplot_titles=["Antes de Hi-C (LA + UL)", "Resultado final con Hi-C"])
    vistos = set()

    def barra(col, y, x0, ancho, color, nombre, texto, **m):
        fig.add_bar(y=y, x=ancho, base=x0, orientation="h", width=0.62, name=nombre, legendgroup=nombre,
                    showlegend=nombre not in vistos, customdata=texto,
                    marker=dict(color=color, line=dict(color="white", width=1.5), **m),
                    hovertemplate="%{y}: %{customdata}<extra></extra>", row=1, col=col)
        vistos.add(nombre)
    for col in (1, 2):
        barra(col, filas, [0] * len(filas), [len(T[n]) for n in filas], "#e9ecf0", "Sin ensamblar",
              [f"{len(T[n]):,} nt reales" for n in filas])
    grupos = {"Un solo haplotipo": ([], [], [], []), "Compartido (LOH)": ([], [], [], [])}
    for s in r["antes"]:
        if len(s) >= 1000:
            l = _colocar(s, T)
            y, x, w, t = grupos["Un solo haplotipo" if len(l) == 1 else "Compartido (LOH)"]
            for n, p in l:
                y.append(n); x.append(p); w.append(len(s)); t.append(f"pieza de {len(s):,} nt")
    for (nombre, (y, x, w, t)), color in zip(grupos.items(), ("#8a94a3", HOM)):
        if y:
            barra(1, y, x, w, color, nombre, t)
    a, det = r["andamiaje"], r["metricas"]["+ Andamiaje con Hi-C"]["detalle"]
    por_hap, huecos, puntas = {1: ([], [], [], []), 2: ([], [], [], [])}, ([], [], [], []), ([], [])
    for an, d in zip(a["andamios"], det):
        lug = []
        for c, _ in an["partes"]:
            l = [p for p in _colocar(a["contigs"][c], T) if p[0] == d["origen"]]
            if l:
                n, p = l[0]
                L = len(a["contigs"][c])
                lug.append((p, p + L))
                for v, z in zip(por_hap[an["hap"]], (n, p, L, f"ruta de {L:,} nt, haplotipo {an['hap']}")):
                    v.append(z)
        lug.sort()
        for (_, f1), (i2, _) in zip(lug, lug[1:]):
            for v, z in zip(huecos, (d["origen"], f1, i2 - f1, "hueco de rDNA unido con Hi-C")):
                v.append(z)
        if d["completo"]:
            puntas[0].extend([0, len(T[d["origen"]])])
            puntas[1].extend([d["origen"]] * 2)
    for h in (1, 2):
        if por_hap[h][0]:
            barra(2, *por_hap[h][:3], COLOR[h], f"Haplotipo {h}", por_hap[h][3])
    if huecos[0]:
        barra(2, *huecos[:3], "white", "Hueco unido con Hi-C", huecos[3], pattern=dict(shape="/", fgcolor=SUAVE))
    fig.add_scatter(x=puntas[0], y=puntas[1], mode="markers", marker=dict(size=9, color=TINTA), name="Telómero",
                    hovertemplate="telómero de %{y}<extra></extra>", row=1, col=2)
    fig.update_layout(barmode="overlay")
    alto = 190 + 30 * len(filas)
    _estilo(fig, "Cromosomas completos: antes y después de usar Hi-C", alto, True)
    fig.update_yaxes(categoryorder="array", categoryarray=filas[::-1], showgrid=False)
    fig.update_xaxes(title="posición (nt)", gridcolor=REJILLA, zeroline=False)
    fig.update_layout(margin=dict(l=80, b=100), legend=dict(y=-90 / (alto - 180)))
    return fig


def fig_mapa_hic(r):
    """Mapa de contactos Hi-C sobre los andamios finales."""
    m, a = r["mapa"], r["andamiaje"]["andamios"]
    k = len(m["matriz"])
    z = [[math.log10(v) if v else None for v in f] for f in m["matriz"]]
    paso = m["total"] / k
    ejes = [i * paso + paso / 2 for i in range(k)]
    fig = go.Figure(go.Heatmap(z=z, x=ejes, y=ejes, customdata=m["matriz"],
                               colorscale=[[0, "#dcebfd"], [0.5, "#5a9fec"], [1, "#0d3a75"]],
                               colorbar=dict(title="pares", tickvals=[0, 1, 2, 3, 4], ticktext=["1", "10", "100", "1000", "10 mil"]),
                               hovertemplate="%{customdata} pares<extra></extra>"))
    for x in m["limites"][1:-1]:
        fig.add_vline(x=x, line=dict(color=SUAVE, width=1))
        fig.add_hline(y=x, line=dict(color=SUAVE, width=1))
    det = r["metricas"]["+ Andamiaje con Hi-C"]["detalle"]
    grandes = [i for i, x in enumerate(a) if len(x["sec"]) > 0.02 * m["total"]]
    med = [(m["limites"][i] + m["limites"][i + 1]) / 2 for i in grandes]
    rot = [str(det[i]["origen"]) for i in grandes]
    _estilo(fig, "Contactos Hi-C sobre los andamios finales (cada cuadro es un cromosoma)", 720, True)
    fig.update_xaxes(tickvals=med, ticktext=rot, showgrid=False, tickangle=-60)
    fig.update_yaxes(tickvals=med, ticktext=rot, showgrid=False, autorange="reversed")
    fig.update_layout(margin=dict(l=90, b=90))
    return fig


def fig_faseo_diploide(r):
    """Un renglón por componente: arriba un haplotipo, abajo el otro."""
    f, g, T = r["faseo"], r["g"], r["verdad"].sec
    lug = {}
    for n in f["grandes"]:
        l = _colocar(g.sec[n], T)
        lug[n] = (l[0][0], l[0][1] + len(g.sec[n]) / 2) if l else ("?", 0)
    comps = {}
    for n in f["grandes"]:
        comps.setdefault(lug[n][0].rsplit("_h", 1)[0], []).append(n)
    # primero los que de verdad necesitaron Hi-C: más de un nodo por haplotipo
    orden = sorted(comps, key=lambda c: -len(comps[c]))[:8]
    fig, pos, vistos = go.Figure(), {}, set()
    for i, c in enumerate(orden):
        for n in comps[c]:
            pos[n] = (lug[n][1], -i * 2.4 + (0.5 if f["fase"][n] == 1 else -0.5))
    tope = max([w for e, w in f["peso"].items() if w > 0 and e <= set(pos)], default=1)
    for e, w in sorted(f["peso"].items(), key=lambda t: t[1]):
        a, b = sorted(e)
        if a not in pos or b not in pos:
            continue
        juntos = f["fase"][a] == f["fase"][b]
        if w < 0:
            nom, est = "Homólogos (separados)", dict(color=ROJO, width=1.5, dash="dot")
        elif juntos:
            nom, est = "Contactos dentro del haplotipo", dict(color="#5b6675", width=1 + 7 * w / tope)
        else:
            nom, est = "Contactos cortados", dict(color="#c3c9d1", width=1 + 7 * w / tope)
        (x0, y0), (x1, y1) = pos[a], pos[b]
        alto = 0.45 * (1 if y0 > y1 - 1e-9 and f["fase"][a] == 1 else -1) if juntos else 0
        xs = [x0 + (x1 - x0) * t / 12 for t in range(13)]
        ys = [y0 + (y1 - y0) * t / 12 + alto * math.sin(math.pi * t / 12) for t in range(13)]
        fig.add_scatter(x=xs, y=ys, mode="lines", line=est, name=nom, legendgroup=nom, showlegend=nom not in vistos,
                        hovertemplate=f"{f['contactos'].get(e, 0)} contactos únicos<extra></extra>")
        vistos.add(nom)
    for h in (1, 2):
        ns = [n for n in pos if f["fase"][n] == h]
        fig.add_scatter(x=[pos[n][0] for n in ns], y=[pos[n][1] for n in ns], mode="markers",
                        marker=dict(size=22, color=COLOR[h], line=dict(color="white", width=2)), name=f"Haplotipo {h}",
                        customdata=[[lug[n][0], len(g.sec[n])] for n in ns],
                        hovertemplate="origen real %{customdata[0]}<br>%{customdata[1]:,} nt<extra></extra>")
    _estilo(fig, "Faseo: Hi-C y Kernighan-Lin reparten los nodos en dos haplotipos", 190 + 130 * len(orden), True)
    fig.update_yaxes(tickvals=[-i * 2.4 for i in range(len(orden))], ticktext=[f"chr {c}" for c in orden],
                     showgrid=False, zeroline=False, range=[-2.4 * (len(orden) - 1) - 1.25, 1.25])
    fig.update_xaxes(title="posición del nodo en el cromosoma real (nt)", gridcolor=REJILLA, zeroline=False)
    fig.update_layout(legend=dict(y=-95 / (60 + 130 * len(orden))), margin=dict(b=110))
    return fig


def reporte_diploide(r, ruta=None):
    m = r["metricas"]
    fin = m[list(m)[-1]]
    qv = lambda q: "sin errores" if q == math.inf else f"{q:.1f}"
    t1 = _tabla_html([[e, f"{x['piezas']:,}", f"{x['n50']:,}", f"{x['completos']} de {x['moleculas']}", qv(x["qv"]),
                       f"{x['completitud']:.2f} %", f"{x['hamming']:.3f} %"] for e, x in m.items()],
                     ["Etapa", "Piezas", "N50 (nt)", "Cromosomas completos", "QV", "Completitud", "Error de Hamming"])
    t2 = _tabla_html([[d["origen"] or "sin asignar", f"{d['largo']:,}", "sí" if d["completo"] else "no",
                       "sí" if d["huecos"] else "no", "sí" if d["exacto"] else "no"] for d in fin["detalle"]],
                     ["Cromosoma real", "Longitud (nt)", "Completo", "Tiene hueco", "Idéntico al original"])
    return _documento("Genoma completo diploide con las ideas de Verkko2", [
        ("p", f"Cromosomas reales completos en dos haplotipos: {fin['moleculas']} moléculas y "
              f"{r['verdad'].total:,} nt. Las lecturas, el segundo haplotipo y las copias de rDNA son simulados."),
        ("h", "Resultado"),
        ("p", f"{fin['completos']} de {fin['moleculas']} cromosomas quedaron de telómero a telómero, "
              f"{fin['t2t_sin_huecos']} de ellos sin huecos. Error de Hamming: {fin['hamming']:.3f} %."),
        ("f", fig_cromosomas(r)), ("x", t1),
        ("h", "Cómo separa los haplotipos"), ("f", fig_faseo_diploide(r)), ("f", fig_mapa_hic(r)),
        ("h", "Detalle por cromosoma"), ("x", t2)], ruta or os.path.join(SALIDA, "reporte_genoma_completo.html"))


# ------------------------------------------------------------------- salidas
def mostrar(fig, nombre, abrir=True):
    os.makedirs(SALIDA, exist_ok=True)
    ruta = os.path.join(SALIDA, nombre + ".html")
    fig.write_html(ruta, include_plotlyjs=True, auto_play=False,
                   config=dict(scrollZoom=True, displaylogo=False, responsive=True))
    if abrir:
        webbrowser.open("file://" + os.path.abspath(ruta))
    return ruta


def _tabla_html(filas, cab):
    c = "".join(f"<th>{html.escape(str(x))}</th>" for x in cab)
    f = "".join("<tr>" + "".join(f"<td>{html.escape(str(x))}</td>" for x in fila) + "</tr>" for fila in filas)
    return f"<div class=t><table><thead><tr>{c}</tr></thead><tbody>{f}</tbody></table></div>"


def reporte(r1, r2, exp=None, ruta=None):
    """Un único HTML, sin internet, con todo lo necesario para exponer."""
    fmt_qv = lambda q: "sin errores" if q == math.inf else f"{q:.1f}"
    m = r2["metricas"]
    final = m[list(m)[-1]]
    tabla = _tabla_html([[e, f"{x['piezas']:,}", f"{x['n50']:,}", f"{x['t2t']} de {x['moleculas']}", fmt_qv(x["qv"]),
                          f"{x['completitud']:.1f} %", f"{x['hamming']:.2f} %"] for e, x in m.items()],
                        ["Etapa", "Piezas", "N50 (nt)", "T2T", "QV", "Completitud", "Error de Hamming"])
    partes = [
        ("h", "Parte 1. Ensamblaje euleriano"),
        ("p", f"Fragmento real de {len(r1['original'])} nt, {len(r1['lecturas'])} lecturas de 30 nt con solapamiento "
              f"de 21 y {len(r1['kmers'])} k-mers distintos. {r1['mensaje']} Similitud con el original: "
              f"{euler.texto_similitud(r1['original'], r1['secuencia'])}."),
        ("f", fig_grafo(r1)), ("f", fig_recorrido(r1)),
        ("h", "Por qué no basta"),
        ("p", "Si una repetición es más larga que k, hay varios caminos eulerianos igual de válidos y el grafo no puede "
              "decir cuál es el verdadero. Verkko2 resuelve esto con lecturas más largas y con Hi-C."),
        ("f", fig_ambiguedad()),
        ("h", "Parte 2. Mini-Verkko2"),
        ("p", f"Genoma diploide simulado a partir de ADN real: 2 cromosomas, 2 haplotipos, "
              f"{sum(map(len, r2['datos'].verdad.values())):,} nt. El ensamblador no recibe la respuesta; el genoma "
              "simulado solo se usa para evaluar y dibujar."),
        ("f", fig_etapas_grafo(r2)), ("f", fig_faseo(r2)), ("f", fig_contactos(r2)), ("f", fig_andamios(r2)),
        ("h", "Resultados"), ("f", fig_comparacion(r2)), ("x", tabla),
        ("p", f"Resultado final: {final['t2t']} de {final['moleculas']} cromosomas de telómero a telómero, "
              f"{final['t2t_sin_huecos']} sin huecos. El hueco que queda es el arreglo de rDNA. QV y completitud se "
              "calculan con k-mers de 31 nt; los huecos no cuentan como error.")]
    if exp:
        g = exp["repeticiones"]
        partes += [("h", "¿Se repite el resultado?"),
                   ("p", f"En {g['n']} genomas simulados distintos, {g['completos']} terminaron con los 4 cromosomas "
                         f"completos y bien faseados."), ("f", fig_barrido(exp))]
    return _documento("Ensamblaje con grafos de De Bruijn: del camino euleriano a Mini-Verkko2", partes,
                      ruta or os.path.join(SALIDA, "reporte.html"))


def _documento(titulo, partes, ruta):
    cuerpo, primero = [], True
    for tipo, x in partes:
        if tipo == "h":
            cuerpo.append(f"<h2>{html.escape(x)}</h2>")
        elif tipo == "p":
            cuerpo.append(f"<p>{html.escape(x)}</p>")
        elif tipo == "x":
            cuerpo.append(x)
        else:
            cuerpo.append("<div class=f>" + x.to_html(full_html=False, include_plotlyjs=primero, auto_play=False,
                                                       config=dict(displaylogo=False, responsive=True)) + "</div>")
            primero = False
    doc = f"""<!DOCTYPE html><html lang="es"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>{html.escape(titulo)}</title><style>
body{{font:16px/1.6 "Segoe UI",Arial,sans-serif;color:{TINTA};background:#fff;max-width:1100px;margin:0 auto;padding:32px 20px}}
h1{{font-size:28px;margin:0 0 4px}}h2{{font-size:21px;margin:44px 0 8px}}p{{max-width:75ch}}
.f{{margin:16px 0 28px}}.t{{overflow-x:auto}}table{{border-collapse:collapse;width:100%;font-size:14px}}
th,td{{padding:8px 10px;border-bottom:1px solid {REJILLA};text-align:right}}th:first-child,td:first-child{{text-align:left}}
</style></head><body><h1>{html.escape(titulo)}</h1>
{''.join(cuerpo)}</body></html>"""
    os.makedirs(os.path.dirname(ruta), exist_ok=True)
    with open(ruta, "w", encoding="utf-8") as f:
        f.write(doc)
    return ruta
