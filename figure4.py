#!/usr/bin/env python3
"""Figure 4 - loss of motility and the retained secretion repertoire.
Usage: python3 figure4.py [motilidade.tsv] [competicao.tsv]"""
import sys, collections, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HOME = "/home/mestre-leandro/uba953"
MOT = sys.argv[1] if len(sys.argv) > 1 else HOME + "/16_motilidade/motilidade_por_genoma.tsv"
COM = sys.argv[2] if len(sys.argv) > 2 else HOME + "/18_competicao/competicao_por_genoma.tsv"
SAIDA = "figure4.pdf"

NOVO = {"UBA953": "Argosoma", "UBA8828": "Tiphysoma", "CALNBE01": "Rhamnosisoma",
        "CAMFKE01": "Sialidosoma", "Spyradosoma": "Spyradosoma"}
ORD4 = ["Argosoma", "Tiphysoma", "Sialidosoma", "Rhamnosisoma", "Spyradosoma",
        "Opitutales outgroup"]
SIST = ["Sec/Tat", "T2SS", "T1SS", "T3SS", "T6SS"]
# rpoD and rpoN: general sigma factors that KEGG lists in the flagellar
# assembly module but which are not flagellar parts. Excluded from the count.
SIGMA = {"K03086", "K03092"}
RAMPA = LinearSegmentedColormap.from_list("az", ["#F0F0F0", "#DCE6EF", "#1F4E79"])
rng = np.random.default_rng(7)


def tsv(p):
    L = open(p).read().rstrip("\n").split("\n")
    c = L[0].split("\t")
    return [dict(zip(c, l.split("\t"))) for l in L[1:]]


def grupo_de(g):
    return "Opitutales outgroup" if g.startswith("EXT") else NOVO.get(g, g)


Rm, Rc = tsv(MOT), tsv(COM)

# denominator: genomes actually screened. Every screened genome carries
# Sec/Tat (universal housekeeping), so the competition table gives the set.
SCREEN = {r["accession"]: grupo_de(r["grupo"]) for r in Rc}
comsec = {r["accession"] for r in Rc if r["sistema"] == "Sec/Tat"}
assert comsec == set(SCREEN), "not every screened genome has Sec/Tat; denominator invalid"
print("genomes screened:", dict(collections.Counter(SCREEN.values())))

flag = collections.defaultdict(set)
quim = collections.defaultdict(set)
for r in Rm:
    if r["categoria"] == "flagelo" and r["chave"] not in SIGMA:
        flag[r["accession"]].add(r["chave"])
    if r["categoria"] == "quimiotaxia":
        quim[r["accession"]].add(r["chave"])

FLAG, QUIM = {}, {}
for g in ORD4:
    accs = [a for a, v in SCREEN.items() if v == g]
    FLAG[g] = [len(flag.get(a, ())) for a in accs]
    QUIM[g] = [len(quim.get(a, ())) for a in accs]
    print("  %-22s n=%2d  flagellum %s  chemotaxis %s"
          % (g, len(accs), sorted(FLAG[g]), sorted(QUIM[g])))

tem = collections.defaultdict(set)
for r in Rc:
    tem[(r["accession"], r["sistema"])].add(r["KO"])
M4 = np.zeros((len(ORD4), len(SIST)))
for i, g in enumerate(ORD4):
    accs = [a for a, v in SCREEN.items() if v == g]
    for j, s in enumerate(SIST):
        M4[i, j] = 100.0 * sum(1 for a in accs if tem.get((a, s))) / len(accs)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.titlelocation": "left", "axes.titleweight": "regular",
    "savefig.dpi": 400, "savefig.bbox": "tight", "figure.dpi": 400,
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.grid": False,
})


def caixas(ax, dados, rot):
    """Individual points with a median tick; no box.

    A box asserts one population with a centre, and neither row has that. In
    the five genera the values are all zero and the box degenerates into a
    line. In the outgroup the distribution is bimodal in both panels: for the
    flagellum, 49 genomes sit at 5 KOs or fewer and 28 at 26 to 34, with
    nothing between, so a box spans 0 to 29 and puts a median on a value no
    genome has. That is the figure contradicting the result the paper reports.
    Points plus a median tick say what was measured and assert nothing else.
    """
    ys = list(range(len(ORD4) - 1, -1, -1))
    dat = [np.array(dados.get(g, []), float) for g in ORD4]
    for d, y in zip(dat, ys):
        if len(d) == 0:
            continue
        ax.plot(d, y + rng.uniform(-0.17, 0.17, len(d)), ls="", marker="o",
                ms=3.2, color="#5F5F5F", alpha=0.95, mew=0.45, mec="white",
                zorder=6)
        ax.plot([np.median(d)] * 2, [y - 0.30, y + 0.30], color="#222222",
                lw=1.7, solid_capstyle="butt", zorder=7)
    ax.set_yticks(ys)
    ax.set_yticklabels(ORD4)
    for lab, g in zip(ax.get_yticklabels(), ORD4):
        if g != "Opitutales outgroup":
            lab.set_fontstyle("italic")
    ax.set_ylim(-0.75, len(ORD4) - 0.25)
    ax.set_xlabel(rot)
    ax.margins(x=0.06)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


fig = plt.figure(figsize=(7.16, 2.95))
gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.78, 0.80], wspace=0.14)
axa = fig.add_subplot(gs[0]); axb = fig.add_subplot(gs[1]); axc = fig.add_subplot(gs[2])
caixas(axa, FLAG, "Flagellar structural\ngenes (KOs)")
caixas(axb, QUIM, "Chemotaxis\ngenes (KOs)")
axb.tick_params(axis="y", labelleft=False)

im = axc.imshow(M4, cmap=RAMPA, vmin=0, vmax=100, aspect="auto", zorder=2)
axc.set_xticks(range(len(SIST)))
axc.set_xticklabels(SIST, rotation=38, ha="right")
axc.set_yticks(range(len(ORD4)))
axc.tick_params(length=0, labelleft=False)
for s in axc.spines.values():
    s.set_visible(False)
axc.set_xticks(np.arange(-.5, len(SIST), 1), minor=True)
axc.set_yticks(np.arange(-.5, len(ORD4), 1), minor=True)
axc.grid(which="minor", color="white", lw=1.3)
cb = fig.colorbar(im, ax=axc, fraction=0.075, pad=0.05)
cb.set_label("Genomes with\nsystem (%)")
cb.set_ticks([0, 50, 100])
cb.outline.set_visible(False)

for ax, letra, dx in ((axa, "a)", -0.47), (axb, "b)", -0.05), (axc, "c)", -0.05)):
    ax.text(dx, 1.04, letra, transform=ax.transAxes, fontweight="bold",
            fontsize=10, va="bottom", ha="left")

fig.savefig(SAIDA)
print("written", SAIDA)
