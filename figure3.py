#!/usr/bin/env python3
"""Figure 3 - genome architecture across the five genera of the UBA953 family.
Usage: python3 figure3.py [estreitamento.tsv] [pseudogenes.tsv]"""
import sys, collections, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HOME = "/home/mestre-leandro/uba953"
EST = sys.argv[1] if len(sys.argv) > 1 else HOME + "/06_estreitamento/metricas_por_genoma.tsv"
PSE = sys.argv[2] if len(sys.argv) > 2 else HOME + "/08_pseudogenes/metricas_por_genoma.tsv"
SAIDA = "figure3.pdf"

NOVO = {"UBA953": "Argosoma", "UBA8828": "Tiphysoma", "CALNBE01": "Rhamnosisoma",
        "CAMFKE01": "Sialidosoma", "Spyradosoma": "Spyradosoma"}
# vertical order identical to the tree in Figure 2a
ORDEM = ["Argosoma", "Tiphysoma", "Sialidosoma", "Rhamnosisoma", "Spyradosoma"]
rng = np.random.default_rng(7)


def tsv(p):
    L = open(p).read().rstrip("\n").split("\n")
    c = L[0].split("\t")
    return [dict(zip(c, l.split("\t"))) for l in L[1:]]


def resumo(rows, campo):
    d = collections.defaultdict(list)
    for r in rows:
        try:
            v = float(r[campo])
        except (ValueError, KeyError):
            continue
        d[NOVO.get(r["clado"], r["clado"])].append(v)
    return d


Re, Rp = tsv(EST), tsv(PSE)
print("narrowing: %d genomes | pseudogenes: %d genomes" % (len(Re), len(Rp)))

PAINEIS = [("tam_est_mb", Re, "Estimated genome size (Mb)"),
           ("dens", Re, "Coding density (%)"),
           ("espac_por_mb", Rp, "Intergenic spacers per Mb"),
           ("frac_com_hit", Rp, "Spacers with a protein hit (%)")]

for campo, rows, rot in PAINEIS:
    d = resumo(rows, campo)
    print("\n%s" % rot)
    for g in ORDEM:
        v = d.get(g, [])
        print("  %-14s n=%3d  median %7.2f" % (g, len(v), np.median(v) if v else float("nan")))

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.titlelocation": "left", "axes.titleweight": "regular",
    "savefig.dpi": 400, "savefig.bbox": "tight", "figure.dpi": 400,
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.grid": False,
})

fig, axs = plt.subplots(2, 2, figsize=(7.95, 5.0))
for k, (campo, rows, rot) in enumerate(PAINEIS):
    ax = axs[k // 2][k % 2]
    d = resumo(rows, campo)
    total = 0
    for i, g in enumerate(ORDEM):
        y = 4 - i
        v = np.array(d.get(g, []), float)
        total += len(v)
        if len(v) == 0:
            continue
        if len(v) >= 3:                       # median only where it means something
            m = np.median(v)
            ax.plot([m, m], [y - 0.30, y + 0.30], color="#222222", lw=1.6,
                    solid_capstyle="butt", zorder=3)
        ax.plot(v, y + rng.uniform(-0.16, 0.16, len(v)), ls="", marker="o",
                ms=3.2 if len(v) <= 20 else 2.5, color="#5F5F5F",
                alpha=0.40 if len(v) > 40 else 0.95,
                mew=0.45 if len(v) <= 20 else 0, mec="white", zorder=6)
    ax.set_yticks([4, 3, 2, 1, 0])
    ax.set_yticklabels(ORDEM)
    for lab in ax.get_yticklabels():
        lab.set_fontstyle("italic")
    ax.set_ylim(-0.75, 4.75)
    ax.set_xlabel(rot)
    ax.margins(x=0.05)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.text(1.0, 1.03, "n = %d" % total, transform=ax.transAxes,
            ha="right", va="bottom", fontsize=7, color="#6B6B6B")

for ax, letra in zip(axs.ravel(), ("a)", "b)", "c)", "d)")):
    ax.text(-0.30, 1.02, letra, transform=ax.transAxes, fontweight="bold",
            fontsize=10, va="bottom", ha="left")
fig.subplots_adjust(wspace=0.55, hspace=0.60)
fig.savefig(SAIDA)
print("\nwritten", SAIDA)
