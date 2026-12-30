"""
PASO 1 de Verkko2 - Entrada de datos (simulada, a escala reducida).

Con un genoma real de NCBI se fabrica un genoma diploide en miniatura con dos
cromosomas acrocéntricos y las mismas dificultades que describe el artículo:

  chrA: tel | distal | rDNA... | única | REP | única | HOMOCIGOTA | única | tel
  chrB: tel | distal | rDNA... | única | REP | única | tel

  REP         copia idéntica en chrA y chrB   -> la resuelven las lecturas UL
  HOMOCIGOTA  igual en ambos haplotipos       -> la resuelve el faseo con Hi-C
  rDNA        arreglo en tándem muy largo     -> solo se cruza con andamiaje Hi-C
"""
import random
from dataclasses import dataclass, field

TEL_INI, TEL_FIN = "CCCTAA" * 16, "TTAGGG" * 16      # 96 nt
UNIDAD_RDNA, LARGO_REP, LARGO_HOM = 700, 2500, 8000
BLOQUES = [4000, 6000, 3000, LARGO_HOM, 6000, 4000, 5000, 8000, LARGO_REP, UNIDAD_RDNA]
MIN_GENOMA = sum(BLOQUES)


@dataclass
class Config:
    semilla: int = 7
    tasa_variantes: float = 1 / 300   # diferencias entre haplotipos
    cob_la: int = 25                  # cobertura por haplotipo, lecturas largas y precisas
    largo_la: int = 1500
    error_la: float = 0.002
    cob_ul: int = 15                  # cobertura por haplotipo, lecturas ultralargas
    largo_ul: int = 6000
    error_ul: float = 0.015
    pares_hic: int = 40000
    ruido_hic: float = 0.10           # contactos entre moléculas distintas
    k: int = 101                      # k inicial del grafo


@dataclass
class Datos:
    verdad: dict                      # {"A_h1": secuencia, ...}
    regiones: dict                    # {"A_h1": [(nombre, ini, fin), ...]}
    la: list = field(default_factory=list)
    ul: list = field(default_factory=list)
    hic: list = field(default_factory=list)


def _otra(rng, b):
    return rng.choice([x for x in "ACGT" if x != b])


def _variar(rng, sec, tasa):
    """Sustituciones (90 %) e indels cortos (10 %) para el segundo haplotipo."""
    out, i = [], 0
    while i < len(sec):
        if rng.random() < tasa:
            t = rng.random()
            if t < 0.90:
                out.append(_otra(rng, sec[i]))
            elif t < 0.95:
                out.append(sec[i] + "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 3))))
            else:
                i += rng.randint(0, 2)
        else:
            out.append(sec[i])
        i += 1
    return "".join(out)


def simular_genoma(base, cfg):
    if len(base) < MIN_GENOMA:
        raise ValueError(f"Se necesita una secuencia de al menos {MIN_GENOMA:,} nt; "
                         f"esta tiene {len(base):,}.")
    rng = random.Random(cfg.semilla)
    ini = rng.randint(0, len(base) - MIN_GENOMA)
    b = []
    for L in BLOQUES:
        b.append(base[ini:ini + L])
        ini += L
    rep, uni = b[8], b[9]
    plano = {
        "A": [("telómero", TEL_INI), ("distal", b[0]), ("rDNA", None), ("única", b[1]), ("repetición", rep),
              ("única", b[2]), ("homocigota", b[3]), ("única", b[4]), ("telómero", TEL_FIN)],
        "B": [("telómero", TEL_INI), ("distal", b[5]), ("rDNA", None), ("única", b[6]), ("repetición", rep),
              ("única", b[7]), ("telómero", TEL_FIN)]}
    verdad, regiones = {}, {}
    for cr, partes in plano.items():
        for h in (1, 2):
            sec, reg, pos = [], [], 0
            for nombre, s in partes:
                if nombre == "rDNA":
                    s = uni * rng.randint(14, 18)
                elif h == 2 and nombre in ("distal", "única"):
                    s = _variar(rng, s, cfg.tasa_variantes)
                sec.append(s)
                reg.append((nombre, pos, pos + len(s)))
                pos += len(s)
            verdad[f"{cr}_h{h}"], regiones[f"{cr}_h{h}"] = "".join(sec), reg
    return verdad, regiones


def _con_errores(rng, s, tasa, indels):
    if tasa <= 0:
        return s
    out = []
    for c in s:
        if rng.random() < tasa:
            t = rng.random()
            if not indels or t < 0.5:
                out.append(_otra(rng, c))
            elif t < 0.75:
                out.append(c + rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def _lecturas(rng, verdad, cob, largo, desv, error, indels):
    """Lecturas al azar; las que caen en un extremo se cortan en el telómero."""
    lect = []
    for s in verdad.values():
        for _ in range(int(cob * (len(s) + largo) / largo)):
            n = int(min(max(rng.gauss(largo, desv), largo * 0.6), largo * 1.25))
            i = rng.randint(-n + 1, len(s) - 1)
            r = s[max(i, 0):i + n]
            if len(r) >= 200:
                lect.append(_con_errores(rng, r, error, indels))
    rng.shuffle(lect)
    return lect


def _pares_hic(rng, verdad, cfg, largo=100):
    """La probabilidad de contacto cae como 1/distancia; una fracción es ruido."""
    nombres = list(verdad)
    pesos = [len(verdad[n]) for n in nombres]
    leer = lambda n, p: _con_errores(rng, verdad[n][p:p + largo], 0.002, False)
    pares = []
    while len(pares) < cfg.pares_hic:
        n = rng.choices(nombres, pesos)[0]
        maxp = len(verdad[n]) - largo
        x = rng.randint(0, maxp)
        if rng.random() < cfg.ruido_hic:
            m = rng.choices(nombres, pesos)[0]
            y = rng.randint(0, len(verdad[m]) - largo)
        else:
            m, d = n, int(200 * (maxp / 200) ** rng.random())
            y = x + rng.choice((-d, d))
            if not 0 <= y <= maxp:
                continue
        pares.append((leer(n, x), leer(m, y)))
    return pares


def simular(base, cfg):
    verdad, regiones = simular_genoma(base, cfg)
    rng = random.Random(cfg.semilla + 1)
    return Datos(verdad, regiones,
                 la=_lecturas(rng, verdad, cfg.cob_la, cfg.largo_la, 150, cfg.error_la, False),
                 ul=_lecturas(rng, verdad, cfg.cob_ul, cfg.largo_ul, 600, cfg.error_ul, True),
                 hic=_pares_hic(rng, verdad, cfg))
