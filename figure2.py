#!/usr/bin/env python3
"""Figure 2 - phylogenomic tree of the UBA953 family and AAI between genera.
Usage: python3 figure2.py [arvore_202.treefile] [censo_por_genoma.tsv]"""
import sys, collections, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TREE = sys.argv[1] if len(sys.argv) > 1 else "/var/tmp/uba953tree/uba953_scg.treefile"
CENSO = sys.argv[2] if len(sys.argv) > 2 else "/home/mestre-leandro/uba953/02_habitat/censo_por_genoma.tsv"
SAIDA = "figure2.pdf"

NOVO = {"UBA953": "Argosoma", "UBA8828": "Tiphysoma", "CALNBE01": "Rhamnosisoma",
        "CAMFKE01": "Sialidosoma", "Spyradosoma": "Spyradosoma"}
ORDH = ["Spyradosoma", "Rhamnosisoma", "Sialidosoma", "Tiphysoma", "Argosoma"]
MAPA = {"agua doce - lago": "Freshwater", "agua doce - rio": "Freshwater",
        "agua (indef.)": "Freshwater", "agua marinha": "Marine",
        "estuario/costeiro": "Marine", "hospedeiro animal": "Gut",
        "solo": "Soil/sediment", "turfa/pantano": "Soil/sediment",
        "sedimento (indef.)": "Soil/sediment", "nao classificado": "Other"}
CLASSES = ["Freshwater", "Marine", "Soil/sediment", "Gut", "Other"]
# Genomas do clado reduzido no grupo externo (zero modulo completo, < 1,1 Mb),
# de uba953_53_reduction_events.py. Constante porque esta figura nao le a
# anotacao; se o numero mudar la, muda aqui.
N_REDUZ = 15
CORES = {"Freshwater": "#1F4E79", "Marine": "#3C7FB1", "Soil/sediment": "#A8CCE4",
         "Gut": "#B5401F", "Other": "#C4C4C4"}

# mean AAI between and within genera (DIAMOND reciprocal best hits)
AAI = {("Spyradosoma", "Spyradosoma"): 72.11, ("Rhamnosisoma", "Rhamnosisoma"): 63.36,
       ("Tiphysoma", "Tiphysoma"): 75.57, ("Argosoma", "Argosoma"): 77.26,
       ("Spyradosoma", "Rhamnosisoma"): 55.54, ("Spyradosoma", "Sialidosoma"): 56.15,
       ("Spyradosoma", "Tiphysoma"): 54.01, ("Spyradosoma", "Argosoma"): 53.84,
       ("Rhamnosisoma", "Sialidosoma"): 58.47, ("Rhamnosisoma", "Tiphysoma"): 55.63,
       ("Rhamnosisoma", "Argosoma"): 55.35, ("Sialidosoma", "Tiphysoma"): 57.31,
       ("Sialidosoma", "Argosoma"): 57.11, ("Tiphysoma", "Argosoma"): 63.85}


def canon(a):
    a = a.strip()
    for p in ("GB_", "RS_"):
        if a.startswith(p):
            a = a[len(p):]
    return a


class No:
    __slots__ = ("filhos", "pai", "nome", "bl", "rot")

    def __init__(s):
        s.filhos = []; s.pai = None; s.nome = None; s.bl = 0.0; s.rot = None


def ler(nw):
    """Newick with internal labels (SH-aLRT/UFboot) preserved."""
    nw = nw.strip().rstrip(";")
    raiz = No(); atual = raiz; i = 0; n = len(nw)
    while i < n:
        c = nw[i]
        if c == "(":
            f = No(); f.pai = atual; atual.filhos.append(f); atual = f; i += 1
        elif c == ",":
            f = No(); f.pai = atual.pai; atual.pai.filhos.append(f); atual = f; i += 1
        elif c == ")":
            atual = atual.pai; i += 1
        elif c == ":":
            j = i + 1
            while j < n and nw[j] not in "(),":
                j += 1
            atual.bl = float(nw[i + 1:j]); i = j
        else:
            j = i
            while j < n and nw[j] not in "(),:":
                j += 1
            if atual.filhos:
                atual.rot = nw[i:j]
            else:
                atual.nome = nw[i:j]
            i = j
    return raiz


def todos(no, out):
    out.append(no)
    for f in no.filhos:
        todos(f, out)
    return out


def pontas(no):
    if not no.filhos:
        return [no]
    out = []
    for f in no.filhos:
        out.extend(pontas(f))
    return out


def ufb(rot):
    if not rot:
        return None
    try:
        return float(rot.split("/")[-1])
    except ValueError:
        return None


# ---------- data
linhas = open(CENSO).read().rstrip("\n").split("\n")
cab = linhas[0].split("\t")
ia, ig, ih = cab.index("accession"), cab.index("genero"), cab.index("habitat")
GENERO, HABITAT = {}, {}
for ln in linhas[1:]:
    c = ln.split("\t")
    GENERO[canon(c[ia])] = c[ig]
    HABITAT[canon(c[ia])] = c[ih]

raiz = ler(open(TREE).read())
PT = pontas(raiz)
gen_de = {p.nome: NOVO[GENERO[canon(p.nome)]] for p in PT if canon(p.nome) in GENERO}
hab_de = {n: MAPA[HABITAT[canon(n)]] for n in gen_de}
FAM = set(gen_de)
print("tips: %d | family: %d | outgroup: %d" % (len(PT), len(FAM), len(PT) - len(FAM)))

sob = {}
def desce(no):
    if not no.filhos:
        sob[id(no)] = {no.nome}
    else:
        s = set()
        for f in no.filhos:
            s |= desce(f)
        sob[id(no)] = s
    return sob[id(no)]
desce(raiz)

INT = [n for n in todos(raiz, []) if n.filhos]
nfam = next(n for n in INT if sob[id(n)] == FAM)
INTFAM = [n for n in todos(nfam, []) if n.filhos]
print("family monophyletic, support %s | internal nodes %d, with UFboot>=95: %d"
      % (nfam.rot, len(INTFAM), sum(1 for n in INTFAM if (ufb(n.rot) or 0) >= 95)))

def ordem(no, out):
    if not no.filhos:
        if no.nome in FAM:
            out.append(no)
        return out
    for f in no.filhos:
        ordem(f, out)
    return out
ORD = ordem(nfam, [])

blocos = []
for i, p in enumerate(ORD):
    g = gen_de[p.nome]
    if blocos and blocos[-1][0] == g:
        blocos[-1][2] = i
    else:
        blocos.append([g, i, i])
for b in blocos:
    print("  %-14s rows %3d-%3d  n=%d" % (b[0], b[1], b[2], b[2] - b[1] + 1))

X = {}
def prof(no, x):
    x += no.bl
    X[id(no)] = x
    for f in no.filhos:
        prof(f, x)
prof(nfam, 0.0)
Y = {id(p): i for i, p in enumerate(ORD)}
def ypos(no):
    if not no.filhos:
        return Y[id(no)]
    vs = [ypos(f) for f in no.filhos]
    Y[id(no)] = (min(vs) + max(vs)) / 2.0
    return Y[id(no)]
ypos(nfam)

M = np.full((5, 5), np.nan)
for i, a in enumerate(ORDH):
    for j, b in enumerate(ORDH):
        v = AAI.get((a, b)) or AAI.get((b, a))
        if v is not None:
            M[i, j] = v

# ---------- figure
plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.titlelocation": "left", "axes.titleweight": "regular",
    "savefig.dpi": 400, "savefig.bbox": "tight", "figure.dpi": 400,
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.grid": False,
})

fig = plt.figure(figsize=(8.45, 5.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.52, 1.0], height_ratios=[1.0, 0.40],
                      wspace=0.40, hspace=0.26)
axa = fig.add_subplot(gs[:, 0])
axb = fig.add_subplot(gs[0, 1])
axl = fig.add_subplot(gs[1, 1])

XSTRIP, XBRAC = 1.00, 1.09
for k, (g, i0, i1) in enumerate(blocos):
    if k % 2 == 0:
        axa.add_patch(plt.Rectangle((-0.03, i0 - 0.5), XBRAC + 0.03, i1 - i0 + 1,
                                    facecolor="#F2F2F2", edgecolor="none", zorder=0))

def ramos(no):
    xp = X[id(no.pai)] if no.pai is not None and id(no.pai) in X else 0.0
    axa.plot([xp, X[id(no)]], [Y[id(no)], Y[id(no)]], color="#333333",
             lw=0.55, solid_capstyle="round", zorder=2)
    if no.filhos:
        ys = [Y[id(f)] for f in no.filhos]
        axa.plot([X[id(no)]] * 2, [min(ys), max(ys)], color="#333333",
                 lw=0.55, solid_capstyle="round", zorder=2)
        for f in no.filhos:
            ramos(f)
ramos(nfam)

bem = [n for n in INTFAM if (ufb(n.rot) or 0) >= 95]
axa.scatter([X[id(n)] for n in bem], [Y[id(n)] for n in bem],
            s=2.6, color="#333333", zorder=4, linewidths=0)

yo = 132.0
axa.plot([0.0, 0.0], [Y[id(nfam)], yo], color="#333333", lw=0.55, zorder=2)
axa.plot([0.0, 0.10], [yo, yo], color="#333333", lw=0.55, zorder=2)
axa.add_patch(plt.Polygon([[0.10, yo], [0.50, yo - 4.0], [0.50, yo + 4.0]],
                          closed=True, facecolor="#D9D9D9", edgecolor="#333333",
                          lw=0.6, zorder=3))
# A cunha e decorativa, desenhada em posicao fixa, e nao um desenho da topologia
# do grupo externo: parti-la em duas exigiria escolher onde o clado reduzido se
# liga, o que esta figura nao sabe. O rotulo afirma so o que o dado sustenta.
# As duas linhas sao separadas em PONTOS, nao em unidades de dado: a escala do
# eixo y e o numero de pontas da arvore, que muda, e o eixo esta invertido, de
# modo que um deslocamento em unidades de dado sobe ou desce conforme o caso.
# Em offset points o afastamento acompanha o corpo da fonte e a linha principal
# fica sempre acima.
axa.annotate("Opitutales outgroup (%d)" % (len(PT) - len(FAM)),
             xy=(0.53, yo), xytext=(0, 6), textcoords="offset points",
             va="center", ha="left", fontsize=7.5, annotation_clip=False)
axa.annotate("includes one reduced clade (%d, < 1.1 Mb)" % N_REDUZ,
             xy=(0.53, yo), xytext=(0, -6), textcoords="offset points",
             va="center", ha="left", fontsize=6.5, color="#6B6B6B",
             annotation_clip=False)

for i, p in enumerate(ORD):
    axa.add_patch(plt.Rectangle((XSTRIP, i - 0.5), 0.05, 1.0,
                                facecolor=CORES[hab_de[p.nome]], edgecolor="none", zorder=3))
for g, i0, i1 in blocos:
    axa.plot([XBRAC, XBRAC], [i0 - 0.4, i1 + 0.4], color="#333333", lw=1.4,
             solid_capstyle="butt", zorder=3)
    axa.text(XBRAC + 0.025, (i0 + i1) / 2, "%s (%d)" % (g, i1 - i0 + 1),
             va="center", ha="left", fontsize=8, style="italic")

axa.plot([0.0, 0.1], [146.0, 146.0], color="#333333", lw=1.2, solid_capstyle="butt")
axa.text(0.115, 146.0, "0.1 substitutions per site", va="center", ha="left", fontsize=7)
axa.set_xlim(-0.04, 1.50)
axa.set_ylim(150, -4)
axa.set_xticks([]); axa.set_yticks([])
for s in axa.spines.values():
    s.set_visible(False)

# LINEAR scale from 53 to 78. A diverging norm centred on 58 splits the bar
# into two halves of equal size covering very different value ranges
# (5 AAI points below against 20 above), so that colour stops being
# proportional to distance. The 58% family boundary is left to the caption
# in the manuscript, not drawn on the figure.
im = axb.imshow(M, cmap="Purples", vmin=53.0, vmax=78.0, aspect="equal", zorder=2)
axb.set_xticks(range(5)); axb.set_yticks(range(5))
axb.set_xticklabels(ORDH, rotation=38, ha="right", style="italic")
axb.set_yticklabels(ORDH, style="italic")
axb.tick_params(length=0)
for s_ in axb.spines.values():
    s_.set_visible(False)
axb.set_xticks(np.arange(-.5, 5, 1), minor=True)
axb.set_yticks(np.arange(-.5, 5, 1), minor=True)
axb.grid(which="minor", color="white", lw=1.2)
cb = fig.colorbar(im, ax=axb, fraction=0.046, pad=0.04)
cb.set_label("Mean AAI (%)")
cb.set_ticks([55, 58, 65, 70, 75])
cb.outline.set_visible(False)

axl.axis("off")
maos = [plt.Rectangle((0, 0), 1, 1, color=CORES[c]) for c in CLASSES]
maos.append(plt.Line2D([], [], marker="o", ls="", ms=3.2, color="#333333"))
axl.legend(maos, CLASSES + ["UFboot \u2265 95"], loc="upper left",
           bbox_to_anchor=(-0.02, 1.02), ncol=2, frameon=False,
           handlelength=1.0, handleheight=0.9, columnspacing=1.2,
           handletextpad=0.5, labelspacing=0.6)

for ax, letra, dx, dy in ((axa, "a)", 0.00, 1.005), (axb, "b)", -0.32, 1.02)):
    ax.text(dx, dy, letra, transform=ax.transAxes, fontweight="bold",
            fontsize=10, va="bottom", ha="left")

fig.savefig(SAIDA)
print("written", SAIDA)
