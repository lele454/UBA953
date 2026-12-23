#!/usr/bin/env python3
"""Redoes the glycan trees with all 77 Opitutales instead of 14."""
import glob, gzip, os, random, re, subprocess, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
MUC = f"{TRAB}/mucina"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA = f"{PROJ}/14_mucinase"
FAM = ["GH33", "GH29", "GH20", "GH95", "GH109"]
MAX_CAT = 150
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
random.seed(1)

fasttree = next((f"{ENV}/{n}" for n in ("FastTree", "fasttree", "FastTreeMP")
                 if os.path.exists(f"{ENV}/{n}")), None)
if not fasttree:
    sys.exit("FastTree ausente")

FONTES = [
    (f"{TRAB}/bio/ext_cazy.domtbl", f"{TRAB}/ext_todos.faa", "ext"),
    (f"{TRAB}/bio/cazy_proteomas.domtbl", f"{TRAB}/bio/proteomas.faa", "fam"),
    (f"{MUC}/ref_cazy.domtbl", f"{MUC}/referencias.faa", "ref"),
]
for tbl, fa, _ in FONTES:
    if not os.path.exists(tbl) or not os.path.exists(fa):
        sys.exit(f"faltando: {tbl if not os.path.exists(tbl) else fa}")


def le_cazy(tbl):
    melhor = {}
    for ln in open(tbl):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 23:
            continue
        try:
            qlen, hf, ht, ev = int(c[5]), int(c[15]), int(c[16]), float(c[6])
        except ValueError:
            continue
        if qlen and (ht - hf) / qlen < 0.35:
            continue
        f = re.sub(r"\.hmm$", "", c[3]).split("_")[0]
        if c[0] not in melhor or ev < melhor[c[0]][1]:
            melhor[c[0]] = (f, ev)
    return {k: v[0] for k, v in melhor.items()}


def le_faa(cam):
    seqs, nome, buf = {}, None, []
    for ln in open(cam):
        if ln.startswith(">"):
            if nome:
                seqs[nome] = "".join(buf)
            nome, buf = ln[1:].strip().split()[0], []
        else:
            buf.append(ln.strip())
    if nome:
        seqs[nome] = "".join(buf)
    return seqs


clado = {}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz", "rt",
               encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        clado[a] = dict(y.split("__", 1)
                        for y in p[i["gtdb_taxonomy"]].split(";")).get("g", "?")

# collection: family -> category -> [(base_label, sequence)]
coleta = defaultdict(lambda: defaultdict(list))
vistos = set()
for tbl, fa, tipo in FONTES:
    print(f"lendo {os.path.basename(tbl)}...", flush=True)
    atrib, seqs = le_cazy(tbl), le_faa(fa)
    for sid, f in atrib.items():
        if f not in FAM or sid not in seqs:
            continue
        acc = sid.split("|")[0]
        if tipo == "ref":
            cat = "REF_" + "_".join(sid.split("|")[1].split("_")[:2])
        else:
            g = clado.get(acc)
            cat = g if g else "EXT"
        chave = (f, acc, seqs[sid][:40])
        if chave in vistos:
            continue
        vistos.add(chave)
        coleta[f][cat].append(seqs[sid])

for f in FAM:
    tot = sum(len(v) for v in coleta[f].values())
    print(f"{f}: {tot} sequences in {len(coleta[f])} categorias")

for f in FAM:
    fa = f"{MUC}/{f}_77.faa"
    n = 0
    with open(fa, "w") as out:
        for cat, lst in sorted(coleta[f].items()):
            if len(lst) > MAX_CAT:
                lst = random.sample(lst, MAX_CAT)
            for k, s in enumerate(lst):
                n += 1
                out.write(f">{cat}_{k}\n{s}\n")
    if n < 8:
        print(f"{f}: so {n} sequences, skipping")
        continue
    aln = f"{MUC}/{f}_77.aln"
    print(f"\n{f}: alinhando {n} sequences...", flush=True)
    r = subprocess.run([f"{ENV}/muscle", "-align", fa, "-output", aln],
                       env=amb, capture_output=True, text=True)
    nal = sum(1 for l in open(aln) if l.startswith(">")) if os.path.exists(aln) else 0
    if nal < 8:
        print(f"  ERROR in muscle: {(r.stderr or r.stdout).strip()[-250:]}")
        continue
    tre = f"{SAIDA}/{f}.tree"
    with open(tre, "w") as o:
        rt = subprocess.run([fasttree, "-lg", aln], env=amb,
                            stdout=o, stderr=subprocess.PIPE, text=True)
    t = os.path.getsize(tre)
    print(f"  {nal} aligned -> tree {t} bytes"
          + ("" if t > 50 else f"  ERROR: {rt.stderr.strip()[-200:]}"))

print("\n>>> SCRIPT FINISHED <<<")
