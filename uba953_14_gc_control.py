#!/usr/bin/env python3
"""Is the GC delta an effect of habitat or of genomic GC?"""
import gzip, math
from collections import defaultdict

META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
FA = "/var/tmp/uba953_anot/espacadores.fna"
AGUA, HOSP = {"UBA953", "UBA8828"}, {"Spyradosoma", "CALNBE01", "CAMFKE01"}

clado, gcgen = {}, {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        tax = dict(x.split("__", 1) for x in p[i["gtdb_taxonomy"]].split(";"))
        clado[acc] = tax.get("g", "?")
        try:
            gcgen[acc] = float(p[i["gc_percentage"]])
        except (ValueError, KeyError):
            pass

gc, nt, atual = defaultdict(int), defaultdict(int), None
for ln in open(FA):
    if ln.startswith(">"):
        atual = ln[1:].split("|")[0]
    elif atual:
        s = ln.strip().upper()
        gc[atual] += s.count("G") + s.count("C"); nt[atual] += len(s) - s.count("N")

d = {a: {"c": clado[a], "gc": gcgen[a], "delta": gcgen[a] - 100*gc[a]/nt[a]}
     for a in nt if nt[a] > 2000 and a in gcgen and a in clado}


def postos(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0]*len(v); i = 0
    while i < len(o):
        j = i
        while j+1 < len(o) and v[o[j+1]] == v[o[i]]:
            j += 1
        m = (i+j)/2+1
        for k in range(i, j+1):
            r[o[k]] = m
        i = j+1
    return r


def spearman(x, y):
    n = len(x); rx, ry = postos(x), postos(y)
    mx, my = sum(rx)/n, sum(ry)/n
    num = sum((a-mx)*(b-my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a-mx)**2 for a in rx)*sum((b-my)**2 for b in ry))
    if den == 0:
        return 0.0, 1.0
    rho = num/den
    t = rho*math.sqrt((n-2)/max(1-rho**2, 1e-12))
    return rho, max(2*(1-0.5*math.erfc(-abs(t)/math.sqrt(2))), 1e-16)


def mw(a, b):
    n1, n2 = len(a), len(b); r = postos(a+b)
    U = sum(r[:n1]) - n1*(n1+1)/2; mu = n1*n2/2
    sd = math.sqrt(n1*n2*(n1+n2+1)/12)
    if sd == 0:
        return 1.0
    z = (abs(U-mu)-0.5)/sd
    return max(2*(1-0.5*math.erfc(-z/math.sqrt(2))), 1e-16)


print("=== O delta acompanha o GC genomico? ===")
for rot, sub in (("all", list(d.values())),
                 ("so UBA953", [x for x in d.values() if x["c"] == "UBA953"]),
                 ("so Spyradosoma", [x for x in d.values() if x["c"] == "Spyradosoma"])):
    if len(sub) < 8:
        continue
    rho, p = spearman([x["gc"] for x in sub], [x["delta"] for x in sub])
    print(f"{rot:<16} n={len(sub):>3}  rho={rho:+.3f}  p={p:.3g}")

print("\n=== MATCHED BY GC (55 to 60%) ===")
h = [x["delta"] for x in d.values() if x["c"] in HOSP and 55 <= x["gc"] <= 60]
a = [x["delta"] for x in d.values() if x["c"] in AGUA and 55 <= x["gc"] <= 60]
if a and h:
    print(f"host {sum(h)/len(h):.2f} (n={len(h)})  "
          f"fresh {sum(a)/len(a):.2f} (n={len(a)})  p={mw(a, h):.3g}")
else:
    print(f"empty range on one side: host n={len(h)}, fresh n={len(a)}")
    gcs = sorted(x["gc"] for x in d.values() if x["c"] in AGUA)
    print(f"  GC fresh: min {gcs[0]:.1f}, median {gcs[len(gcs)//2]:.1f}, max {gcs[-1]:.1f}")
print("\n>>> SCRIPT FINISHED <<<")
