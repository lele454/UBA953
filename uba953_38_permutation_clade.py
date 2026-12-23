#!/usr/bin/env python3
"""
Permutation per clade and per enzyme family, over a fixed topology.

Question: excluding its own clade, does the nearest neighbour of each gut
sequence belong to another gut clade, to a mucin reference, to outgroup
Opitutales or to the aquatic clades -- more than expected from the share of
leaves each category holds?

Null: shuffles the category labels over the fixed topology, preserving the
number of leaves of each category. This discounts both target size and the
non-independence of sequences that share the same neighbour.
"""
import glob, os, sys, random
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from uba953_24_read_trees import parse, dijkstra

SAIDA = os.path.expanduser("~/uba953/14_mucinase")
GUT   = ("Spyradosoma", "CALNBE01", "CAMFKE01")
NPERM = 2000
random.seed(20261221)


def cat(r):
    if r.startswith("REF_"):
        return "REF"
    for g in GUT:
        if r.startswith(g):
            return g
    if r.startswith(("UBA953", "UBA8828")):
        return "AQUA"
    return "OPIT"


def classifica(c_viz, c_self):
    """Category of the neighbour, from the point of view of a sequence of clade c_self."""
    return "outro clado intestinal" if c_viz in GUT else c_viz


def conta(ordem, rotulos, folhas):
    """Given each leaf's label, counts neighbours per gut clade.
    'ordem[f]' = leaves sorted by increasing distance from f."""
    cnt = defaultdict(lambda: defaultdict(int))
    for f in folhas:
        cl = rotulos[f]
        if cl not in GUT:
            continue
        for v in ordem[f]:
            if rotulos[v] != cl:
                cnt[cl][classifica(rotulos[v], cl)] += 1
                break
    return cnt


def bh(ps):
    """Benjamini-Hochberg; returns q in the original order."""
    n = len(ps)
    idx = sorted(range(n), key=lambda i: ps[i])
    q = [0.0] * n
    menor = 1.0
    for r, i in enumerate(reversed(idx), start=1):
        menor = min(menor, ps[i] * n / (n - r + 1))
        q[i] = menor
    return q


linhas = []          # (family, clade, category, obs, exp, p)
pool_obs = defaultdict(lambda: defaultdict(int))
pool_nul = defaultdict(lambda: defaultdict(lambda: [0] * NPERM))
pool_n   = defaultdict(int)

for cam in sorted(glob.glob(f"{SAIDA}/*.tree")):
    fam = os.path.basename(cam)[:-5]
    txt = open(cam).read().strip().rstrip(";")
    if not txt:
        print(f"[warning] {fam}: empty tree")
        continue

    viz, rot = parse(txt)
    folhas = [v for v in viz if len(viz[v]) == 1 and rot[v]]
    real = {v: cat(rot[v]) for v in folhas}
    if sum(1 for v in folhas if real[v] in GUT) < 3:
        print(f"[warning] {fam}: fewer than 3 gut sequences")
        continue

    # full distances, once per tree
    ordem = {}
    for f in folhas:
        d = dijkstra(viz, f)
        ordem[f] = [v for _, v in sorted(
            ((d[v], v) for v in folhas if v in d and v != f), key=lambda t: t[0])]

    obs = conta(ordem, real, folhas)

    # nulo
    etiquetas = [real[v] for v in folhas]
    nulo = defaultdict(lambda: defaultdict(lambda: [0] * NPERM))
    for k in range(NPERM):
        random.shuffle(etiquetas)
        perm = dict(zip(folhas, etiquetas))
        c = conta(ordem, perm, folhas)
        for cl in c:
            for k2, v2 in c[cl].items():
                nulo[cl][k2][k] = v2

    print(f"\n=== {fam} ===")
    cats = ("outro clado intestinal", "REF", "OPIT", "AQUA")
    for cl in GUT:
        n = sum(obs[cl].values())
        if n == 0:
            continue
        pool_n[cl] += n
        print(f"  {cl}  (n = {n})")
        for k in cats:
            o = obs[cl].get(k, 0)
            dist = nulo[cl][k]
            esp = sum(dist) / NPERM
            p = (1 + sum(1 for x in dist if x >= o)) / (1 + NPERM)
            linhas.append((fam, cl, k, o, esp, p))
            marca = "  <<<" if (p < 0.05 and o > esp) else ""
            print(f"    {k:<24} obs {o:>3}   esp {esp:>6.2f}   p {p:.4f}{marca}")
            pool_obs[cl][k] += o
            for i in range(NPERM):
                pool_nul[cl][k][i] += dist[i]

# multiple correction over the per-family tests
ps = [l[5] for l in linhas]
qs = bh(ps)
print("\n=== significativos apos Benjamini-Hochberg (q < 0,05) ===")
achou = False
for (fam, cl, k, o, esp, p), q in zip(linhas, qs):
    if q < 0.05 and o > esp:
        achou = True
        print(f"  {fam:<7} {cl:<14} {k:<24} obs {o:>3} / esp {esp:>6.2f}  p {p:.4f}  q {q:.4f}")
if not achou:
    print("  none")

print("\n=== pooled per clade (five families summed) ===")
for cl in GUT:
    n = pool_n[cl]
    if n == 0:
        continue
    print(f"  {cl}  (n = {n})")
    for k in ("outro clado intestinal", "REF", "OPIT", "AQUA"):
        o = pool_obs[cl][k]
        dist = pool_nul[cl][k]
        esp = sum(dist) / NPERM
        p = (1 + sum(1 for x in dist if x >= o)) / (1 + NPERM)
        marca = "  <<<" if (p < 0.05 and o > esp) else ""
        print(f"    {k:<24} obs {o:>3} ({100*o/n:>3.0f}%)   esp {esp:>6.2f}   p {p:.4f}{marca}")

print("\n>>> SCRIPT FINISHED <<<")
