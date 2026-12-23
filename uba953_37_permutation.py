#!/usr/bin/env python3
"""Permutation test: are the REF sequences closer to the gut ones than chance?"""
import glob, os, random, re
from collections import defaultdict
from heapq import heappush, heappop
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from uba953_24_read_trees import parse, dijkstra, categoria  # reaproveita

SAIDA = "/home/mestre-leandro/uba953/14_mucinase"
N_PERM = 2000
random.seed(1)

for cam in sorted(glob.glob(f"{SAIDA}/*.tree")):
    fam = os.path.basename(cam)[:-5]
    txt = open(cam).read().strip().rstrip(";")
    if not txt:
        continue
    viz, rot = parse(txt)
    folhas = [v for v in viz if len(viz[v]) == 1 and rot[v]]
    cat = {v: categoria(rot[v]).split(":")[0] for v in folhas}
    guts = [v for v in folhas if cat[v] == "GUT"]
    naog = [v for v in folhas if cat[v] != "GUT"]
    if not guts or not naog:
        continue

    # nearest non-gut neighbour of each gut sequence (fixed topology)
    vizinho = []
    for g in guts:
        d = dijkstra(viz, g)
        cand = sorted(((d[v], v) for v in naog if v in d), key=lambda t: t[0])
        if cand:
            vizinho.append(cand[0][1])
    if not vizinho:
        continue

    rotulos = [cat[v] for v in naog]
    n_ref = sum(1 for r in rotulos if r == "REF")
    obs = sum(1 for v in vizinho if cat[v] == "REF")

    maior = 0
    for _ in range(N_PERM):
        perm = rotulos[:]
        random.shuffle(perm)
        mapa = dict(zip(naog, perm))
        if sum(1 for v in vizinho if mapa[v] == "REF") >= obs:
            maior += 1
    p = (maior + 1) / (N_PERM + 1)
    esp = len(vizinho) * n_ref / len(naog)
    print(f"{fam:<8} REF {n_ref}/{len(naog)} non-gut leaves  |  "
          f"vizinhos REF: observado {obs}/{len(vizinho)}, esperado {esp:.1f}  |  "
          f"p = {p:.4f}")
print("\n>>> SCRIPT FINISHED <<<")
