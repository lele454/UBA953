#!/usr/bin/env python3
"""Reads the gene trees: whose neighbours are the gut enzymes?"""
import glob, os, re
from collections import defaultdict
from heapq import heappush, heappop

SAIDA = "/home/mestre-leandro/uba953/14_mucinase"
GUT = ("Spyradosoma", "CALNBE01", "CAMFKE01")
AQUA = ("UBA953", "UBA8828")


def categoria(rot):
    if rot.startswith("REF_"):
        return "REF:" + "_".join(rot.split("_")[1:3])
    if rot.startswith(GUT):
        return "GUT"
    if rot.startswith(AQUA):
        return "AQUA"
    return "OPIT"


def parse(s):
    viz = defaultdict(list); rot = {}; c = [0]

    def novo():
        c[0] += 1
        return f"n{c[0]}"

    def rec(txt):
        txt = txt.strip()
        if not txt.startswith("("):
            v = novo(); rot[v] = txt.split(":")[0].strip().strip("'\"")
            return v
        prof, partes, ini = 0, [], 1
        for k, ch in enumerate(txt):
            if ch == "(":
                prof += 1
            elif ch == ")":
                prof -= 1
                if prof == 0:
                    partes.append(txt[ini:k]); break
            elif ch == "," and prof == 1:
                partes.append(txt[ini:k]); ini = k + 1
        v = novo(); rot[v] = ""
        for p in partes:
            d, corte = 0, len(p)
            for k in range(len(p) - 1, -1, -1):
                if p[k] == ")":
                    d += 1
                elif p[k] == "(":
                    d -= 1
                elif p[k] == ":" and d == 0:
                    corte = k; break
            try:
                bl = float(re.split(r"[),]", p[corte+1:])[0]) if corte < len(p) else 0.1
            except ValueError:
                bl = 0.1
            f = rec(p[:corte])
            bl = max(bl, 1e-6)
            viz[v].append((f, bl)); viz[f].append((v, bl))
        return v

    rec(s)
    return viz, rot


def dijkstra(viz, origem):
    d = {origem: 0.0}; fila = [(0.0, origem)]
    while fila:
        dist, x = heappop(fila)
        if dist > d.get(x, 1e18):
            continue
        for y, b in viz[x]:
            nd = dist + b
            if nd < d.get(y, 1e18):
                d[y] = nd; heappush(fila, (nd, y))
    return d


for cam in sorted(glob.glob(f"{SAIDA}/*.tree")):
    fam = os.path.basename(cam)[:-5]
    txt = open(cam).read().strip().rstrip(";")
    if not txt:
        print(f"\n=== {fam}: empty tree ===")
        continue
    viz, rot = parse(txt)
    folhas = [v for v in viz if len(viz[v]) == 1 and rot[v]]
    cat = {v: categoria(rot[v]) for v in folhas}
    cnt = defaultdict(int)
    for v in folhas:
        cnt[cat[v].split(":")[0]] += 1
    print(f"\n=== {fam} ({len(folhas)} folhas: " +
          ", ".join(f"{k} {n}" for k, n in sorted(cnt.items())) + ") ===")

    guts = [v for v in folhas if cat[v] == "GUT"]
    if not guts:
        print("  no sequences from a gut clade")
        continue

    # monophyly of the gut sequences
    def lado(u, v):
        vis, pilha, out = {u}, [v], set()
        while pilha:
            x = pilha.pop()
            if x in vis:
                continue
            vis.add(x)
            if len(viz[x]) == 1 and rot[x]:
                out.add(x)
            for y, _ in viz[x]:
                if y not in vis:
                    pilha.append(y)
        return out

    mono = any(lado(u, v) == set(guts)
               for u in list(viz) for v, _ in viz[u])
    print(f"  gut sequences monophyletic: {'SIM' if mono else 'NO'}")

    # nearest neighbour of each gut sequence
    viz_cnt = defaultdict(int); d_ref, d_opit = [], []
    for g in guts:
        d = dijkstra(viz, g)
        out = sorted(((d[v], v) for v in folhas if v != g and v in d),
                     key=lambda t: t[0])
        nao_gut = [(dd, v) for dd, v in out if cat[v] != "GUT"]
        if nao_gut:
            viz_cnt[nao_gut[0][1] and cat[nao_gut[0][1]].split(":")[0]] += 1
        r = [dd for dd, v in out if cat[v].startswith("REF")]
        o = [dd for dd, v in out if cat[v] in ("AQUA", "OPIT")]
        if r:
            d_ref.append(r[0])
        if o:
            d_opit.append(o[0])
    print("  nearest non-gut neighbour: " +
          "  ".join(f"{k} ({v})" for k, v in
                    sorted(viz_cnt.items(), key=lambda t: -t[1])))
    if d_ref and d_opit:
        mr, mo = sum(d_ref)/len(d_ref), sum(d_opit)/len(d_opit)
        v = ("nearer the REFERENCES" if mr < mo * 0.8 else
             "nearer OPITUTALES" if mo < mr * 0.8 else "equidistantes")
        print(f"  mean distance to REF {mr:.3f}  to Opitutales {mo:.3f}  -> {v}")
print("\n>>> SCRIPT FINISHED <<<")
