"""Pruebas. Uso: python -m pytest tests"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pytest

from nucleo import completo, diploide, euler, evaluacion, faseo, grafo, motor
from nucleo.io_fasta import FASTA_LOCAL, leer_fasta
from nucleo.pipeline import ETAPAS, ejecutar

BASE = leer_fasta(FASTA_LOCAL)[0]
azar = lambda n, s: "".join(random.Random(s).choices("ACGT", k=n))


@pytest.mark.parametrize("L,ini", [(30, 0), (300, 0), (1000, 5000), (2000, 20000)])
def test_euler_reconstruye_exacto(L, ini):
    frag, _ = euler.elegir_fragmento(BASE, L, ini)
    r = euler.ensamblar(frag)
    assert (len(frag) - 30) % 9 == 0
    assert r["secuencia"] == frag and r["similitud"] == 100


def test_hierholzer_usa_cada_arista_una_vez():
    ar = [("a", "b"), ("b", "c"), ("c", "a"), ("a", "d"), ("d", "a"), ("a", "e")]
    ok, ini, _ = euler.analizar_balance(ar)
    cam = euler.hierholzer(ar, ini)
    assert ok and sorted(zip(cam, cam[1:])) == sorted(ar)


def test_sin_recorrido_se_informa():
    assert not euler.analizar_balance([("a", "b"), ("a", "c"), ("a", "d")])[0]
    assert not euler.analizar_balance([("a", "b"), ("c", "d")])[0]


def test_ambiguedad():
    d = euler.demo_ambiguedad(BASE)
    assert d["mismos_kmers"] and d["distintas"] and len(d["reconstruida"]) == len(d["s1"])


def test_correccion_de_errores():
    s = azar(3000, 1)
    lect = [s[i:i + 300] for i in range(0, 2700, 20)]
    mala = lect[50][:150] + ("A" if lect[50][150] != "A" else "C") + lect[50][151:]
    nuevas, n = grafo.corregir_lecturas(lect[:50] + [mala] + lect[51:])
    assert n == 1 and nuevas == lect


def test_lecturas_largas_resuelven_repeticion():
    a, b, c, d, R = (azar(500, s) for s in range(10, 15))
    s1, s2 = a + R + b, c + R + d
    g = grafo.construir([s1, s2], 51, minimo=1)
    assert len(g.sec) == 5
    assert grafo.desenredar(g, [s1, s2] * 3, 1) == 1
    assert sorted(g.sec.values()) == sorted([s1, s2])


def test_kernighan_lin():
    e = lambda a, b: frozenset((a, b))
    peso = {e(1, 2): 5, e(2, 3): 5, e(4, 5): 5, e(5, 6): 5, e(1, 4): -50, e(2, 5): -50, e(3, 6): -50, e(3, 4): 1}
    (A, B), _ = faseo.kernighan_lin([1, 2, 3, 4, 5, 6], peso)
    assert {frozenset(A), frozenset(B)} == {frozenset((1, 2, 3)), frozenset((4, 5, 6))}


def test_n50():
    assert evaluacion.ng50([80, 70, 50, 40, 30, 20], 290) == 70


def test_mini_verkko2_completo():
    r = ejecutar(BASE)
    m = r["metricas"]
    n50 = [m[e]["n50"] for e in ETAPAS]
    assert n50 == sorted(n50)
    assert m[ETAPAS[-1]]["t2t"] == 4 and m[ETAPAS[-1]]["hamming"] < 1
    verdad = "|".join(r["datos"].verdad.values())
    assert all(c in verdad for c in r["andamiaje"]["contigs"])   # cada ruta es exacta, base a base


def test_puente_no_inventa_si_ninguna_lectura_cruza():
    a, b, c, d, R = (azar(n, s) for n, s in ((900, 1), (900, 2), (900, 3), (900, 4), (3000, 5)))
    s1, s2 = a + R + b, c + R + d
    g = grafo.construir([s1, s2], 51, minimo=1)
    trozos = [s[i:i + 1500] for s in (s1, s2) for i in range(0, len(s) - 1499, 100)]
    assert grafo.puentear(g, trozos, exactas=True) == 0 and len(g.sec) == 5


def test_genoma_bacteriano_completo():
    ruta = os.path.join(os.path.dirname(FASTA_LOCAL), "NC_018507.1_Portiera.fasta")
    gen, _ = leer_fasta(ruta)
    (sec, circular), = completo.ejecutar(gen)["contigs"]
    assert circular and len(sec) == len(gen) and sec in gen + gen


def test_genoma_lineal_completo():
    r = completo.ejecutar(BASE, completo.ConfigCompleto(circular=False))
    assert [s for s, _ in r["contigs"]] == [BASE]


def test_kmers_y_hashes_coinciden_en_ambas_hebras():
    s = azar(400, 21)
    f, r = motor.kmers31(motor.codificar(s))
    f2, _ = motor.kmers31(motor.codificar(motor.rc(s)))
    n = len(s) - 30
    assert (r[:n] == f2[:n][::-1]).all()
    f, r = motor.hashes(motor.codificar(s), 101)
    f2, _ = motor.hashes(motor.codificar(motor.rc(s)), 101)
    n = len(s) - 100
    assert (r[:n] == f2[:n][::-1]).all() and len(set(f[:n].tolist())) == n


def test_motor_rapido_iguala_al_simple():
    """El grafo vectorizado contiene los mismos unitigs que el sencillo, más su otra hebra."""
    s = azar(3000, 22)
    s = s + s[500:900] + azar(800, 23)
    simple = grafo.construir([s, motor.rc(s)], 51, minimo=1)
    rapido = motor.construir(motor.Lecturas([motor.codificar(s)]), 51, 1)
    assert sorted(simple.sec.values()) == sorted(rapido.sec.values())


def test_cromosoma_diploide_completo():
    r = diploide.ejecutar(diploide.leer_cromosomas(elegidos=["I"]), diploide.ConfigDiploide(semilla=3))
    m = r["metricas"][diploide.ETAPAS[-1]]
    assert m["completos"] == 2 and m["exactos"] == 2 and m["hamming"] == 0


def test_dos_cromosomas_con_puntas_compartidas_no_se_mezclan():
    """IX y X comparten 20 kb en una punta: antes que unirlos por error, se dejan aparte."""
    ref = diploide.leer_cromosomas(elegidos=["IX", "X"])
    cr = {"IX": ref["IX"][:130_000], "X": ref["X"][:130_000]}
    m = diploide.ejecutar(cr, diploide.ConfigDiploide(semilla=5))["metricas"][diploide.ETAPAS[-1]]
    assert m["mezclas"] == 0 and m["hamming"] < 0.1


def test_similitud_no_redondea():
    s = azar(5000, 31)
    una = s[:2500] + ("A" if s[2500] != "A" else "C") + s[2501:]
    assert euler.distancia_edicion(s, una) == 1 and euler.distancia_edicion(s, s[:100] + s[101:]) == 1
    assert euler.distancia_edicion("kitten", "sitting") == 3
    assert euler.similitud("ACGT", "ACGA") == 75 and euler.similitud("ACGT", "AC") == 50      # fórmula del plan
    assert euler.similitud(s, una) < 100 and euler.texto_similitud(s, una) == "99.9800 %"


def test_errores_bajan_la_similitud_y_las_copias_la_recuperan():
    frag, _ = euler.elegir_fragmento(BASE, 600)
    una = [euler.ensamblar(frag, error=0.01, semilla=i)["similitud"] for i in range(10)]
    varias = [euler.ensamblar(frag, error=0.01, copias=20, semilla=i)["similitud"] for i in range(10)]
    assert max(una) < 100 and sum(x == 100 for x in varias) >= 9


def test_recorrido_en_texto():
    r = euler.ensamblar(euler.elegir_fragmento(BASE, 300)[0])
    l = euler.texto_recorrido(r).strip().split("\n")[2:]
    assert len(l) == r["grafo"].number_of_edges()
    assert all(a.split(" -> ")[1] == b.split(" -> ")[0] for a, b in zip(l, l[1:]))


@pytest.mark.parametrize("solape", range(0, 30))
def test_solapamiento_minimo_es_k_menos_1(solape):
    frag, _ = euler.elegir_fragmento(BASE, 300, solape=solape)
    r = euler.ensamblar(frag, solape=solape)
    assert r["existe"] == (r["secuencia"] == frag) == (solape >= euler.K - 1)
