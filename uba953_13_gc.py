#!/usr/bin/env python3
"""GC of the long spacers against genome GC, per clade."""
import gzip, math
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
FA = "/var/tmp/uba953_anot/espacadores.fna"
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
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
        gc[atual] += s.count("G") + s.count("C")
        nt[atual] += len(s) - s.count("N")

dados = {a: {"clado": clado[a], "gc_esp": 100*gc[a]/nt[a],
             "gc_gen": gcgen[a], "delta": gcgen[a] - 100*gc[a]/nt[a]}
         for a in nt if nt[a] > 2000 and a in gcgen and a in clado}
print(f"{len(dados)} genomes\n")
print(f"{'clado':<14}{'n':>4}{'GC genoma':>12}{'GC espac':>11}{'delta':>9}")
for c in ORDEM:
    s = [d for d in dados.values() if d["clado"] == c]
    if not s:
        continue
    g = lambda k: sum(x[k] for x in s)/len(s)
    print(f"{c:<14}{len(s):>4}{g('gc_gen'):>12.1f}{g('gc_esp'):>11.1f}{g('delta'):>9.2f}")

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

a = [d["delta"] for d in dados.values() if d["clado"] in AGUA]
h = [d["delta"] for d in dados.values() if d["clado"] in HOSP]
n1, n2 = len(a), len(h); r = postos(a+h)
U = sum(r[:n1]) - n1*(n1+1)/2; mu = n1*n2/2
sd = math.sqrt(n1*n2*(n1+n2+1)/12)
z = (abs(U-mu)-0.5)/sd
p = max(2*(1-0.5*math.erfc(-z/math.sqrt(2))), 1e-16)
print(f"\ndelta GC  fresh {sum(a)/n1:.2f} (n={n1})  "
      f"host {sum(h)/n2:.2f} (n={n2})  p={p:.3g}")
print("\n>>> SCRIPT FINISHED <<<")
