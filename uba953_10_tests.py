#!/usr/bin/env python3
"""Mann-Whitney and Spearman with no external dependency, over the metrics already extracted."""
import csv, gzip, math, os
from collections import defaultdict

META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
AGUA, HOSP = {"UBA953", "UBA8828"}, {"Spyradosoma", "CALNBE01"}


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def postos(v):
    ordem = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(ordem):
        j = i
        while j + 1 < len(ordem) and v[ordem[j + 1]] == v[ordem[i]]:
            j += 1
        media = (i + j) / 2 + 1
        for k in range(i, j + 1):
            r[ordem[k]] = media
        i = j + 1
    return r


def ncdf(z):
    return 0.5 * math.erfc(-z / math.sqrt(2))


def mannwhitney(a, b):
    n1, n2 = len(a), len(b)
    r = postos(a + b)
    R1 = sum(r[:n1])
    U = R1 - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2
    cont = defaultdict(int)
    for x in a + b:
        cont[x] += 1
    N = n1 + n2
    corr = sum(t ** 3 - t for t in cont.values())
    sd = math.sqrt(n1 * n2 / 12 * ((N + 1) - corr / (N * (N - 1))))
    if sd == 0:
        return U, 1.0
    z = (abs(U - mu) - 0.5) / sd
    return U, 2 * (1 - ncdf(z))


def spearman(x, y):
    n = len(x)
    rx, ry = postos(x), postos(y)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    if den == 0:
        return 0.0, 1.0
    rho = num / den
    if abs(rho) >= 1 or n < 4:
        return rho, 0.0
    t = rho * math.sqrt((n - 2) / (1 - rho ** 2))
    return rho, 2 * (1 - ncdf(abs(t)))


linhas = []
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
    def col(*c):
        for x in c:
            if x in i:
                return i[x]
    iT = i["gtdb_taxonomy"]
    iD, iS = col("coding_density"), col("genome_size")
    iN, iK = col("n50_contigs", "n50_scaffolds"), col("contig_count", "scaffold_count")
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
        d, s = f(p[iD]), f(p[iS])
        linhas.append({"clado": tax.get("g", "?"), "dens": d,
                       "tam_est": (s / 1e6 * 100 / comp) if s else None,
                       "n50": f(p[iN]), "contigs": f(p[iK]), "compl": comp})

print(f"{len(linhas)} HQ genomes\n")

print("=== CONTROLE: a fragmentacao explica a densidade? ===")
for nome, sub in (("all", linhas),
                  ("so UBA953", [l for l in linhas if l["clado"] == "UBA953"]),
                  ("so Spyradosoma", [l for l in linhas if l["clado"] == "Spyradosoma"])):
    v = [(l["dens"], l["contigs"], l["n50"]) for l in sub
         if l["dens"] and l["contigs"] and l["n50"]]
    if len(v) < 8:
        continue
    rc, pc = spearman([a for a, _, _ in v], [b for _, b, _ in v])
    rn, pn = spearman([a for a, _, _ in v], [c for _, _, c in v])
    print(f"{nome:<16} n={len(v):>3}  densidade~contigs rho={rc:+.3f} p={pc:.3g}   "
          f"densidade~N50 rho={rn:+.3f} p={pn:.3g}")

print("\n=== FRESHWATER vs HOST ===")
for campo, rot, un in (("dens", "densidade codificante", "%"),
                       ("tam_est", "tamanho estimado", " Mb")):
    a = [l[campo] for l in linhas if l["clado"] in AGUA and l[campo]]
    h = [l[campo] for l in linhas if l["clado"] in HOSP and l[campo]]
    U, p = mannwhitney(a, h)
    ma, mh = sum(a) / len(a), sum(h) / len(h)
    print(f"{rot:<24} fresh {ma:.2f}{un} (n={len(a)})  "
          f"host {mh:.2f}{un} (n={len(h)})  "
          f"U={U:.0f}  p={p:.3g}  dif={ma-mh:+.2f}{un}")

print("\n>>> SCRIPT FINISHED <<<")
