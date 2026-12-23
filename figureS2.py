#!/usr/bin/env python3
"""Supplementary Figure 2 - biosynthetic completeness against genome size.

Numbered S2, not S1: the manuscript already has a Figure S1, the 125-genome tree
with every tip labelled, which the Figure 2 legend points to.

This is the size control the biosynthetic comparison needs. The gut outgroup is
not one population: it splits at genome size, and the reduced side is a single
clade. Plotting completeness against size instead of against habitat shows where
the family actually sits.

a) complete modules (of 130) against estimated genome size, every annotated
   genome, family and outgroup
b) the matched size band, 1.5 to 2.5 Mb, as strips with median ticks

No text is drawn on the panels beyond axis and tick labels and the panel letters;
the legend is a key in the figure's whitespace and the caption lives in the
manuscript.

Usage:  python3 figures/figureS2.py [completude_por_genoma_v2.tsv] [bac120_metadata.tsv.gz]
"""
import gzip, os, sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HOME = os.path.expanduser("~/uba953")
COMP = sys.argv[1] if len(sys.argv) > 1 else f"{HOME}/12_biossintese/completude_por_genoma_v2.tsv"
META = sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser("~/db/bac120_metadata.tsv.gz")
SAIDA = sys.argv[3] if len(sys.argv) > 3 else "figureS2.pdf"

CLASSES = ["Family", "Outgroup, host-associated", "Outgroup, environmental"]
CORES = {"Family": "#B5401F", "Outgroup, host-associated": "#1F4E79",
         "Outgroup, environmental": "#A8CCE4"}
MARCA = {"Family": "o", "Outgroup, host-associated": "s", "Outgroup, environmental": "^"}
BANDA = (1.5, 2.5)
rng = np.random.default_rng(7)

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.titleweight": "regular",
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.grid": False,
    "savefig.dpi": 400, "savefig.bbox": "tight", "figure.dpi": 400,
})


def classe(grupo):
    if not grupo.startswith("EXT"):
        return "Family"
    return ("Outgroup, host-associated" if "hospedeiro" in grupo
            else "Outgroup, environmental")


# --------------------------------------------------------------- data
if not os.path.exists(COMP):
    sys.exit(f"[ERRO] {COMP} nao existe; rode o script 21 com --sufixo _v2")
mod, grupo = defaultdict(int), {}
with open(COMP) as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        a = p[i["accession"]]; grupo[a] = p[i["grupo"]]
        if float(p[i["completude"]]) >= 99.9:
            mod[a] += 1

if not os.path.exists(META):
    sys.exit(f"[ERRO] {META} nao existe; passe o caminho do metadata do GTDB "
             "como segundo argumento")
tam = {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); j = {c: k for k, c in enumerate(cab)}
    iT = j.get("genome_size")
    if iT is None:
        sys.exit("[ERRO] o metadata nao tem a coluna genome_size")
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        if a in grupo:
            try:
                tam[a] = float(p[iT]) / 1e6
            except (TypeError, ValueError):
                pass

usaveis = [a for a in grupo if a in tam]
sem_tam = len(grupo) - len(usaveis)
print(f"{len(usaveis)} genomas com tamanho e anotacao"
      + (f"; {sem_tam} sem tamanho no GTDB, deixados de fora" if sem_tam else ""))
for c in CLASSES:
    n = sum(1 for a in usaveis if classe(grupo[a]) == c)
    print(f"  {c:<28}{n:>4}")

# --------------------------------------------------------------- figure
fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.0),
                               gridspec_kw={"width_ratios": [1.65, 1.0]})

for c in CLASSES:
    xs = [tam[a] for a in usaveis if classe(grupo[a]) == c]
    ys = [mod.get(a, 0) for a in usaveis if classe(grupo[a]) == c]
    axa.plot(xs, ys, ls="", marker=MARCA[c], ms=4.2, mfc=CORES[c],
             mec="#FFFFFF", mew=0.45, alpha=0.95, label=c, zorder=3)
axa.set_xlabel("Estimated genome size (Mb)")
axa.set_ylabel("Complete KEGG modules (of 130)")
axa.margins(0.06)
axa.legend(frameon=False, loc="lower right", handletextpad=0.4, borderpad=0.2)

dados, cores_b = [], []
for c in CLASSES:
    v = [mod.get(a, 0) for a in usaveis
         if classe(grupo[a]) == c and BANDA[0] <= tam[a] <= BANDA[1]]
    dados.append(v); cores_b.append(CORES[c])
    print(f"  banda {BANDA[0]}-{BANDA[1]} Mb, {c:<28}"
          f"n={len(v):>3}  mediana={np.median(v) if v else float('nan'):.1f}")

for k, (v, cor) in enumerate(zip(dados, cores_b)):
    if v:
        axb.plot(k + rng.uniform(-0.13, 0.13, len(v)), v, ls="", marker="o",
                 ms=3.6, mfc=cor, mec="#FFFFFF", mew=0.4, alpha=0.85, zorder=3)
        axb.plot([k - 0.26, k + 0.26], [np.median(v)] * 2, color="#333333",
                 lw=1.6, solid_capstyle="butt", zorder=4)
axb.set_xticks(range(len(CLASSES)))
axb.set_xticklabels(["Family", "Outgroup,\nhost-assoc.", "Outgroup,\nenviron."])
axb.set_ylabel("Complete KEGG modules (of 130)")
axb.set_xlim(-0.6, len(CLASSES) - 0.4)
axb.margins(y=0.10)
axb.tick_params(axis="x", length=0)

# contagem de modulos e inteira: sem 7,5 nem 12,5 no eixo
for ax in (axa, axb):
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))

for ax, letra in ((axa, "a"), (axb, "b")):
    ax.text(-0.17, 1.03, letra, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="left")

fig.subplots_adjust(wspace=0.38)
fig.savefig(SAIDA)
print(f"\nwritten: {os.path.abspath(SAIDA)}")
print(">>> SCRIPT FINISHED <<<")
