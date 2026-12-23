#!/usr/bin/env python3
"""Tests whether the coding-density difference between clades is an assembly artefact."""
import csv, gzip, os, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]

def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

linhas = []
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
    def col(*c):
        for x in c:
            if x in i:
                return i[x]
    iT = i["gtdb_taxonomy"]
    iD, iN = col("coding_density"), col("n50_contigs", "n50_scaffolds")
    iK = col("contig_count", "scaffold_count")
    iC = col("checkm2_completeness", "checkm_completeness")
    iX = col("checkm2_contamination", "checkm_contamination")
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[iT]:
            continue
        comp, cont = f(p[iC]), f(p[iX])
        if not comp or comp < 90 or (cont or 0) > 5:
            continue
        tax = dict(x.split("__", 1) for x in p[iT].split(";"))
        linhas.append({"clado": tax.get("g", "?"), "dens": f(p[iD]),
                       "n50": f(p[iN]), "contigs": f(p[iK]), "compl": comp})

print(f"{len(linhas)} HQ genomes\n")
print(f"{'clado':<14}{'n':>4}{'dens%':>9}{'contigs':>10}{'N50 kb':>10}{'compl%':>9}")
for c in ORDEM:
    s = [l for l in linhas if l["clado"] == c]
    if not s:
        continue
    def m(k):
        v = [x[k] for x in s if x[k] is not None]
        return sum(v) / len(v) if v else 0
    print(f"{c:<14}{len(s):>4}{m('dens'):>9.1f}{m('contigs'):>10.0f}"
          f"{m('n50')/1000:>10.1f}{m('compl'):>9.1f}")

try:
    from scipy.stats import spearmanr, mannwhitneyu
except ImportError:
    sys.exit("\nscipy ausente neste interpretador.")

d = [l["dens"] for l in linhas if l["dens"] and l["contigs"]]
k = [l["contigs"] for l in linhas if l["dens"] and l["contigs"]]
n5 = [l["n50"] for l in linhas if l["dens"] and l["n50"]]
d5 = [l["dens"] for l in linhas if l["dens"] and l["n50"]]
print(f"\ndensity vs number of contigs: rho={spearmanr(d,k).statistic:+.3f}  "
      f"p={spearmanr(d,k).pvalue:.3g}")
print(f"densidade vs N50:              rho={spearmanr(d5,n5).statistic:+.3f}  "
      f"p={spearmanr(d5,n5).pvalue:.3g}")

aqua = [l["dens"] for l in linhas if l["clado"] in ("UBA953", "UBA8828") and l["dens"]]
hosp = [l["dens"] for l in linhas if l["clado"] in ("Spyradosoma", "CALNBE01") and l["dens"]]
U, p = mannwhitneyu(aqua, hosp)
print(f"\ndensity freshwater (n={len(aqua)}, {sum(aqua)/len(aqua):.2f}%) vs "
      f"host (n={len(hosp)}, {sum(hosp)/len(hosp):.2f}%): p={p:.3g}")
print("\n>>> SCRIPT FINISHED <<<")
