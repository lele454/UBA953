#!/usr/bin/env python3
"""Are the 81 ancestral families enriched in gut outgroups?"""
import math, os, subprocess, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
SAIDA = f"{PROJ}/17_nucleo_intestinal"
diamond = "/home/mestre-leandro/Downloads/uba953_bin/diamond"

# ---------- habitat of the outgroups ----------
hab = {}
for ln in open(f"{PROJ}/09_ancestral/habitat_externos.tsv"):
    if ln.startswith("accession"):
        continue
    p = ln.rstrip("\n").split("\t")
    hab[p[0]] = p[2]
porhab = defaultdict(set)
for a, h in hab.items():
    porhab[h].add(a)
print("outgroups per habitat: " +
      "  ".join(f"{h}={len(s)}" for h, s in sorted(porhab.items())))

# ---------- query sets ----------
alvo = {}
for ln in open(f"{SAIDA}/nucleo_intestinal.tsv"):
    if ln.startswith("representante"):
        continue
    p = ln.rstrip("\n").split("\t")
    if p[1] == "ancestral":
        alvo[p[0]] = "intestinal"

membros = defaultdict(set)
for ln in open(f"{TRAB}/clust_cluster.tsv"):
    rep, mem = ln.rstrip("\n").split("\t")
    membros[rep].add(mem.split("|")[0])
N = len({a for s in membros.values() for a in s})
for r, s in membros.items():
    if len(s) >= 0.95 * N and r not in alvo:
        alvo[r] = "nucleo"
print(f"{sum(1 for v in alvo.values() if v=='intestinal')} ancestral gut families, "
      f"{sum(1 for v in alvo.values() if v=='nucleo')} core (control)")

fa = f"{TRAB}/anoxia_consultas.faa"
mantem = False
with open(fa, "w") as out:
    for ln in open(f"{TRAB}/clust_rep_seq.fasta"):
        if ln.startswith(">"):
            mantem = ln[1:].split()[0] in alvo
        if mantem:
            out.write(ln if ln.startswith(">") else ln.replace("*", ""))

# ---------- database with real accessions ----------
db = f"{TRAB}/ext_todos.dmnd"
if not os.path.exists(db):
    src = f"{TRAB}/ext_todos.faa"
    if not os.path.exists(src):
        sys.exit(f"could not find {src} (rode o script 26)")
    print("building the database of the 77 outgroups...", flush=True)
    subprocess.run([diamond, "makedb", "--in", src, "-d", db, "--quiet"],
                   check=True)

tab = f"{TRAB}/anoxia_vs_ext.tsv"
if not (os.path.exists(tab) and os.path.getsize(tab) > 500):
    print("running diamond (all hits, not just the best)...", flush=True)
    subprocess.run([diamond, "blastp", "-q", fa, "-d", db, "-o", tab,
                    "--outfmt", "6", "qseqid", "sseqid", "pident",
                    "--max-target-seqs", "500", "--evalue", "1e-5",
                    "--query-cover", "50", "--sensitive", "-p", "8", "--quiet"],
                   check=True)

presenca = defaultdict(set)
for ln in open(tab):
    p = ln.split("\t")
    presenca[p[0]].add(p[1].split("|")[0])
print(f"{len(presenca)} queries with at least one hit\n")

# ---------- fraction per habitat ----------
HAB = ["hospedeiro", "agua marinha", "sedimento", "solo", "agua doce"]
print(f"{'set':<14}{'n':>5}" + "".join(f"{h[:13]:>15}" for h in HAB))
res = defaultdict(list)
for conj in ("intestinal", "nucleo"):
    rs = [r for r, v in alvo.items() if v == conj]
    linha = []
    for h in HAB:
        gs = porhab.get(h, set())
        if not gs:
            linha.append(0.0); continue
        fr = [len(presenca.get(r, set()) & gs) / len(gs) for r in rs]
        linha.append(100 * sum(fr) / len(fr))
    print(f"{conj:<14}{len(rs):>5}" + "".join(f"{v:>14.1f}%" for v in linha))
    for r in rs:
        gh, gm = porhab.get("hospedeiro", set()), porhab.get("agua marinha", set())
        if gh and gm:
            res[conj].append(len(presenca.get(r, set()) & gh) / len(gh)
                             - len(presenca.get(r, set()) & gm) / len(gm))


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


a, b = res["intestinal"], res["nucleo"]
if a and b:
    n1, n2 = len(a), len(b); r = postos(a+b)
    U = sum(r[:n1]) - n1*(n1+1)/2; mu = n1*n2/2
    sd = math.sqrt(n1*n2*(n1+n2+1)/12)
    z = (abs(U-mu)-0.5)/sd
    p = max(2*(1-0.5*math.erfc(-z/math.sqrt(2))), 1e-16)
    print(f"\ngut minus marine bias (fraction of outgroup genomes):")
    print(f"  ancestral gut families: {100*sum(a)/n1:+.1f} pontos (n={n1})")
    print(f"  nucleo (controle):      {100*sum(b)/n2:+.1f} pontos (n={n2})")
    print(f"  Mann-Whitney p = {p:.3g}")

print("\n=== THE THREE FAMILIES OF INTEREST ===")
anot = {}
for ln in open(f"{SAIDA}/nucleo_intestinal.tsv"):
    if ln.startswith("representante"):
        continue
    p = ln.rstrip("\n").split("\t")
    if len(p) > 7 and p[7]:
        anot[p[0]] = p[7]
for alvo_dom in ("FTHFS", "Cyt_bd_oxida_I", "Fer4_12"):
    for r, d in anot.items():
        if d != alvo_dom:
            continue
        print(f"  {alvo_dom:<16}" + "  ".join(
            f"{h[:9]}={len(presenca.get(r,set()) & porhab.get(h,set()))}/"
            f"{len(porhab.get(h,set()))}" for h in HAB))
print("\n>>> SCRIPT FINISHED <<<")
