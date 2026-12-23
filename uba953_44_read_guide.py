#!/usr/bin/env python3
"""Reads a tree's topology: monophyly of each genus and the branching order
of the family relative to the outgroups."""
import os, sys, re
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from uba953_24_read_trees import parse

BASE  = os.path.expanduser("~/uba953")
CENSO = f"{BASE}/02_habitat/censo_por_genoma.tsv"
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
TREE  = sys.argv[1] if len(sys.argv) > 1 else "/var/tmp/uba953tree/guia_red.treefile"


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    return m.group(1) if m else x.strip()


genero = {}
with open(CENSO, errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    ia, ic = cab.index("accession"), cab.index("genero")
    for linha in fh:
        p = linha.rstrip("\n").split("\t")
        if len(p) > max(ia, ic):
            g = p[ic].strip().replace("g__", "")
            if g in ORDEM:
                genero[canon(p[ia].strip())] = g

txt = open(TREE).read().strip().rstrip(";")
viz, rot = parse(txt)


def viz_de(x):
    """Neighbours of x as node names, where viz[x] may be a dict {node: length},
    a set of (node, length) tuples or a set of nodes."""
    v = viz.get(x)
    if not v:
        return ()
    it = v.keys() if isinstance(v, dict) else v
    return tuple(y[0] if isinstance(y, (tuple, list)) else y for y in it)


# diagnostic of the representation, so as not to fail silently again
_amostra = next(iter(viz.values()), None)
print(f"adjacencia: {type(_amostra).__name__} of "
      f"{type(next(iter(_amostra), None)).__name__ if _amostra else 'vazio'}")

folhas = [v for v in list(viz) if len(viz_de(v)) == 1 and rot.get(v)]
cat = {v: genero.get(canon(rot[v]), "EXT") for v in folhas}
cont = defaultdict(int)
for v in folhas:
    cont[cat[v]] += 1
print(f"{TREE}\n{len(folhas)} folhas: " + "  ".join(f"{k}={cont[k]}" for k in ORDEM + ["EXT"]))

# bipartitions: for each internal edge, the composition of the smaller side
fam = {v for v in folhas if cat[v] != "EXT"}
vistos, bips = set(), []
def lado(a, b):
    """leaves reachable from b without passing through a"""
    pilha, vis = [b], {a, b}
    out = set()
    while pilha:
        x = pilha.pop()
        if len(viz_de(x)) == 1 and rot.get(x):
            out.add(x)
        for y in viz_de(x):
            if y not in vis:
                vis.add(y); pilha.append(y)
    return out

for a in list(viz):
    for b in viz_de(a):
        if (b, a) in vistos:
            continue
        vistos.add((a, b))
        s = lado(a, b)
        if len(s) < 2 or len(s) > len(folhas) - 2:
            continue
        menor = s if len(s) <= len(folhas) / 2 else set(folhas) - s
        c = defaultdict(int)
        for v in menor:
            c[cat[v]] += 1
        if c.get("EXT", 0) == 0 and sum(c.values()) >= 2:
            bips.append((sum(c.values()), dict(c)))

print("\nmonophyly (all leaves of the genus on one side, with no outgroup):")
for g in ORDEM:
    n = cont[g]
    if n <= 1:
        print(f"  {g:<14} {n} leaf, not applicable")
        continue
    ok = any(b[1].get(g, 0) == n and len(b[1]) == 1 for b in bips)
    print(f"  {g:<14} {'SIM' if ok else 'NO':<4} ({n} folhas)")

print("\nfamily groupings with no outgroup inside (smaller side of the bipartition):")
for n, c in sorted(set((n, tuple(sorted(c.items()))) for n, c in bips)):
    d = dict(c)
    if len(d) > 1 or sum(d.values()) > 1:
        print(f"  {n:>3} folhas: " + ", ".join(f"{k}={v}" for k, v in sorted(d.items())))
print("\n>>> FINISHED <<<")
