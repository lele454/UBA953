#!/usr/bin/env python3
"""Baseline: Pfam domain enrichment against the non-differential families."""
import math, os, random, subprocess
from collections import Counter, defaultdict

P = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
N_FUNDO = 2000

freq = {}
for ln in open(f"{P}/10_pangenoma/familias_diferenciais.tsv"):
    if ln.startswith("representante"):
        continue
    c = ln.rstrip("\n").split("\t")
    freq[c[0]] = (float(c[3]), float(c[4]))

membros = defaultdict(set)
for ln in open(f"{TRAB}/clust_cluster.tsv"):
    rep, mem = ln.rstrip("\n").split("\t")
    membros[rep].add(mem.split("|")[0])

random.seed(1)
cand = [r for r, s in membros.items() if r not in freq and len(s) >= 10]
fundo = set(random.sample(cand, min(N_FUNDO, len(cand))))
print(f"{len(fundo)} background families (>=10 genomes, non-differential)")

mantem = False
with open(f"{TRAB}/fundo.faa", "w") as out:
    for ln in open(f"{TRAB}/clust_rep_seq.fasta"):
        if ln.startswith(">"):
            mantem = ln[1:].split()[0] in fundo
        if mantem:
            out.write(ln if ln.startswith(">") else ln.replace("*", ""))

dom = f"{TRAB}/funcao/fundo.domtbl"
if not (os.path.exists(dom) and os.path.getsize(dom) > 500):
    print("running hmmsearch Pfam on the background...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch", "--domtblout", dom, "--cpu", "8",
                    "--cut_ga", "/home/mestre-leandro/db/pfam/Pfam-A.hmm",
                    f"{TRAB}/fundo.faa"], env=amb, check=True,
                   stdout=subprocess.DEVNULL)


def melhor(d):
    out = {}
    for ln in open(d):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 23:
            continue
        ev = float(c[6])
        if c[0] not in out or ev < out[c[0]][1]:
            out[c[0]] = (c[3], ev)
    return {k: v[0] for k, v in out.items()}


p_fundo = melhor(dom)
p_dif = {}
for ln in open(f"{P}/11_funcao/representantes_anotados.tsv"):
    if ln.startswith("representante"):
        continue
    c = (ln.rstrip("\n").split("\t") + [""]*6)[:6]
    if c[4]:
        p_dif[c[0]] = c[4]

lado = {}
for r, (fa, fh) in freq.items():
    lado[r] = "FRESH" if fa > fh else "HOSP"

cf = Counter(p_fundo.values())
nf = len(p_fundo)
print(f"fundo anotado: {nf}/{len(fundo)}\n")


def lch(n, k):
    return (-1e18 if k < 0 or k > n else
            math.lgamma(n+1) - math.lgamma(k+1) - math.lgamma(n-k+1))


def fisher(a, b, c, d):
    n = a+b+c+d
    lc = lch(a+c, a) + lch(b+d, b) - lch(n, a+b)
    t = 0.0
    for x in range(0, min(a+c, a+b)+1):
        l = lch(a+c, x) + lch(b+d, a+b-x) - lch(n, a+b)
        if l <= lc + 1e-9:
            t += math.exp(l)
    return min(t, 1.0)


for g in ("FRESH", "HOSP"):
    rs = [r for r in p_dif if lado.get(r) == g]
    cg = Counter(p_dif[r] for r in rs)
    ng = len(rs)
    res = []
    for d, a in cg.items():
        if a < 3:
            continue
        c = cf.get(d, 0)
        res.append((d, a, ng, c, nf, fisher(a, ng-a, c, nf-c)))
    res.sort(key=lambda t: t[5])
    m = max(len(res), 1)
    print(f"=== ENRICHED ON THE SIDE {g} (vs fundo) ===")
    print(f"{'dominio':<24}{'dif':>5}{'/n':>7}{'fundo':>7}{'/n':>7}{'p':>11}{'q':>11}")
    for k, t in enumerate(res[:15], 1):
        q = min(t[5]*m/k, 1.0)
        marca = " *" if q < 0.05 else ""
        print(f"{t[0]:<24}{t[1]:>5}{t[2]:>7}{t[3]:>7}{t[4]:>7}"
              f"{t[5]:>11.2g}{q:>11.2g}{marca}")
    print()
print(">>> SCRIPT FINISHED <<<")
