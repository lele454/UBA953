#!/usr/bin/env python3
"""Figure 1 of the UBA953 paper: ecological distribution of the family in Sandpiper.

a) habitat composition of the metagenomic runs, per taxon
b) relative abundance of the family per habitat class (q1, median, q3)

No number is typed in: both panels come from painel_b_resumo.tsv. The previous
version had panel a's percentages hardcoded and four of them were wrong (family
freshwater 41.9 against a real 47.9; Argosoma 64.1 against 73.1), which inflated
the grey "Other" bar. Computing them keeps it from coming back.

Usage, with no arguments at all:
    python3 figures/figure1.py

Looks for painel_b_resumo.tsv under ~/uba953 and writes
~/uba953/20_figuras/figure1.pdf. To change: --base, --resumo, --out.
"""
import argparse, csv, os, sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ----------------------------------------------------------------- style
# Plain-matplotlib equivalent of the style used in development: open frame,
# three-size ladder (9 / 8 / 7 pt), outward ticks, frameless legend,
# 400 dpi, Type 42 fonts in the PDF.
VERSAO = "2026-12-22e-en"
BASE, MENOR, TICK = 9, 8, 7

def aplica_estilo():
    plt.rcParams.update({
        "font.size": BASE,
        "axes.titlesize": BASE, "axes.labelsize": BASE,
        "legend.fontsize": MENOR,
        "xtick.labelsize": TICK, "ytick.labelsize": TICK,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 3.0, "ytick.major.size": 3.0,
        "legend.frameon": False,
        "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "figure.dpi": 120,
    })

def moldura_aberta(ax, sem_esquerda=False):
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)
    if sem_esquerda:
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=3)

def letra_painel(ax, texto, dx=-0.33, dy=1.10):
    ax.text(dx, dy, texto, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", va="bottom", ha="left")

# ------------------------------------------------------------------ data
TAXS  = ["Family UBA953", "Genus UBA953", "Spyradosoma"]
ROTULO = {"Family UBA953": "All lineages", "Genus UBA953": "Argosoma",
          "Spyradosoma": "Spyradosoma"}
ITALICO = {"Argosoma", "Spyradosoma"}
CAT = ["Freshwater", "Marine", "Soil/sediment", "Engineered", "Gut", "Other"]
CORES = {"Freshwater": "#1F5C99", "Marine": "#4A8FC7", "Soil/sediment": "#8FBEDC",
         "Engineered": "#C9DEEE", "Gut": "#B3421E", "Other": "#BFBFBF"}

def le_resumo(caminho):
    n, q, tot = defaultdict(dict), defaultdict(dict), defaultdict(int)
    with open(caminho, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("taxon"):
                continue
            t, c = r["taxon"], r["classe"]
            n[t][c] = int(r["n"])
            q[t][c] = (float(r["q1"]), float(r["mediana"]), float(r["q3"]))
            tot[t] += int(r["n"])
    faltam = [t for t in TAXS if t not in tot]
    if faltam:
        sys.exit(f"taxon missing from {caminho}: {faltam}\n"
                 f"present: {sorted(tot)}")
    desconhecidas = {c for t in TAXS for c in n[t]} - set(CAT)
    if desconhecidas:
        sys.exit(f"class with no colour defined: {sorted(desconhecidas)} - update CAT/CORES")
    return n, q, tot

# ---------------------------------------------------------------- figure
def figura(n, q, tot, fw=7.85, fh=2.45):
    aplica_estilo()
    pct = {c: [100 * n[t].get(c, 0) / tot[t] for t in TAXS] for c in CAT}
    for i, t in enumerate(TAXS):                      # the bar has to close at 100
        s = sum(pct[c][i] for c in CAT)
        if abs(s - 100) > 1e-6:
            sys.exit(f"{t}: the classes sum to {s:.4f}%, not 100%")

    B = {c: (n["Family UBA953"][c],) + q["Family UBA953"][c]
         for c in CAT if c in n["Family UBA953"]}
    ordem_b = sorted(B, key=lambda c: -B[c][2])       # by median, descending

    fig, (axa, axb) = plt.subplots(
        1, 2, figsize=(fw, fh),
        gridspec_kw={"width_ratios": [1.0, 0.92], "wspace": 0.55})

    y, esq = np.arange(len(TAXS))[::-1], np.zeros(len(TAXS))
    for c in CAT:
        v = np.array(pct[c], float)
        axa.barh(y, v, left=esq, height=0.60, color=CORES[c],
                 edgecolor="white", linewidth=0.6, label=c, zorder=2)
        esq += v
    axa.set_yticks(y)
    axa.set_yticklabels([ROTULO[t] for t in TAXS])
    for lab, t in zip(axa.get_yticklabels(), TAXS):
        if ROTULO[t] in ITALICO:
            lab.set_fontstyle("italic")
    axa.set_xlim(0, 100)
    axa.set_xticks([0, 25, 50, 75, 100])
    axa.set_xlabel("Metagenome runs (%)")
    moldura_aberta(axa, sem_esquerda=True)

    yb = np.arange(len(ordem_b))[::-1]
    for yy, c in zip(yb, ordem_b):
        _, q1, med, q3 = B[c]
        axb.plot([q1, q3], [yy, yy], color=CORES[c], lw=2.6,
                 solid_capstyle="butt", zorder=2)
        axb.plot([med], [yy], marker="o", ms=5.0, color=CORES[c],
                 mec="white", mew=0.9, zorder=3)
    axb.set_yticks(yb)
    axb.set_yticklabels(ordem_b)
    axb.set_xscale("log")
    axb.set_xlim(0.0075, 3.2)
    axb.set_xticks([0.01, 0.1, 1])
    axb.set_xticklabels(["0.01", "0.1", "1"])
    axb.set_xlabel("Relative abundance (%)")
    axb.set_ylim(-0.6, len(ordem_b) - 0.4)
    moldura_aberta(axb, sem_esquerda=True)

    axa.legend(ncol=len(CAT), loc="upper center", bbox_to_anchor=(1.12, -0.33),
               frameon=False, handlelength=1.0, handleheight=0.9,
               columnspacing=1.0, borderaxespad=0, handletextpad=0.4)
    letra_painel(axa, "a)", dx=-0.33)
    letra_painel(axb, "b)", dx=-0.36)
    return fig, pct

RESUMO = "painel_b_resumo.tsv"

def acha_resumo(base, dado):
    """Explicit path if given; otherwise searches under base, recursively."""
    if dado:
        if os.path.exists(dado):
            return dado
        print(f"could not find {dado}; searching under {base}", file=sys.stderr)
    achados = sorted(Path(base).rglob(RESUMO))
    if not achados:
        sys.exit(f"could not find {RESUMO} nowhere under {base}.\n"
                 f"pass --base with the project directory, or --resumo with the "
                 f"path to the file.")
    if len(achados) > 1:
        print(f"warning: {len(achados)} copies of {RESUMO}; using the first:",
              file=sys.stderr)
        for c in achados:
            print(f"   {c}", file=sys.stderr)
    return str(achados[0])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=os.path.expanduser("~/uba953"),
                    help="project directory, where to look for the summary")
    ap.add_argument("--resumo", default=None,
                    help="direct path to painel_b_resumo.tsv")
    ap.add_argument("--out",
                    default=os.path.join(os.path.expanduser("~/uba953/20_figuras"), "figure1.pdf"))
    a = ap.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    caminho = acha_resumo(a.base, a.resumo)
    print(f"figura1.py {VERSAO}  ({os.path.abspath(__file__)})")
    print(f"summary  : {caminho}")

    n, q, tot = le_resumo(caminho)
    fig, pct = figura(n, q, tot)
    fig.savefig(a.out)
    larg = fig.get_tightbbox(fig.canvas.get_renderer()).width
    print(f"\nwritten: {os.path.abspath(a.out)}")
    print(f"  effective width {larg:.2f} in (double column = 7.2 in)")
    if larg > 7.35:
        print("  WARNING: wider than the double column; shorten labels or reduce fw",
              file=sys.stderr)

    print(f"\nruns per taxon: " + ", ".join(f"{ROTULO[t]} {tot[t]}" for t in TAXS))
    print("\npanel a, percentages drawn:")
    print(f"  {'classe':<16}" + "".join(f"{ROTULO[t]:>14}" for t in TAXS))
    for c in CAT:
        print(f"  {c:<16}" + "".join(f"{pct[c][i]:>14.1f}" for i in range(len(TAXS))))

if __name__ == "__main__":
    main()
