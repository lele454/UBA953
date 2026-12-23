#!/usr/bin/env python3
"""Tests on the tree the partitions that AAI suggested - with no external dependency.

Does not reroot the tree: it uses bipartitions. It picks a Puniceicoccaceae genome
as the external reference and, for each edge, takes the side that does NOT contain
that reference. This is equivalent to rooting there, and lets monophyly and sister
group be asked exactly.
"""
import csv, os, shutil, sys
from collections import Counter

PROJ = "/home/mestre-leandro/uba953"
TMP = "/var/tmp/uba953tree"
OUT = os.path.join(PROJ, "05_filogenia")
os.makedirs(OUT, exist_ok=True)

for suf in (".treefile", ".iqtree", ".log", ".contree"):
    o = os.path.join(TMP, "uba953_scg" + suf)
    if os.path.exists(o):
        shutil.copy2(o, os.path.join(OUT, "uba953_scg" + suf))
aln_o = os.path.join(TMP, "gtotree", "Aligned_SCGs.faa")
if os.path.exists(aln_o) and not os.path.exists(os.path.join(OUT, "Aligned_SCGs.faa")):
    shutil.copy2(aln_o, os.path.join(OUT, "Aligned_SCGs.faa"))

NWK = os.path.join(OUT, "uba953_scg.treefile")
if not os.path.exists(NWK):
    sys.exit(f"ERROR: could not find {NWK}")


class No:
    __slots__ = ("filhos", "nome", "rotulo", "tips")
    def __init__(self):
        self.filhos, self.nome, self.rotulo, self.tips = [], None, None, None


def parse(s):
    s = s.strip().rstrip(";")
    pos = [0]
    def ler():
        n = No()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                n.filhos.append(ler())
                if s[pos[0]] == ",":
                    pos[0] += 1
                else:
                    break
            pos[0] += 1                      # closes ')'
            i = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ",():":
                pos[0] += 1
            n.rotulo = s[i:pos[0]] or None
        else:
            i = pos[0]
            while pos[0] < len(s) and s[pos[0]] not in ",():":
                pos[0] += 1
            n.nome = s[i:pos[0]]
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1
            while pos[0] < len(s) and (s[pos[0]].isdigit() or s[pos[0]] in ".eE-+"):
                pos[0] += 1
        return n
    return ler()


def marcar(n):
    if not n.filhos:
        n.tips = frozenset([n.nome])
    else:
        acc = set()
        for f in n.filhos:
            marcar(f)
            acc |= f.tips
        n.tips = frozenset(acc)
    return n.tips


# ---- groups ----
grupo = {}
with open(os.path.join(PROJ, "02_habitat", "censo_por_genoma.tsv"), newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        grupo[r["accession"][3:]] = r["genero"] or "sem_genero"
with open(os.path.join(OUT, "externos.tsv"), newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        grupo[r["accession"]] = "EXT:" + r["familia"]

raiz = parse(open(NWK).read())
todos = marcar(raiz)
print(f"tree with {len(todos)} leaves")
semrot = [t for t in todos if t not in grupo]
if semrot:
    print(f"WARNING: {len(semrot)} leaves with no known label, e.g.: {semrot[:3]}")

ref = next((t for t in sorted(todos) if grupo.get(t) == "EXT:Puniceicoccaceae"),
           next((t for t in sorted(todos) if grupo.get(t, "").startswith("EXT:")), None))
print(f"external reference for orientation: {ref} ({grupo.get(ref)})\n")

clados = {}        # leaf set -> support label
def coletar(n):
    for f in n.filhos:
        coletar(f)
    c = n.tips if ref not in n.tips else frozenset(todos - n.tips)
    if 1 < len(c) < len(todos):
        clados.setdefault(c, n.rotulo)
coletar(raiz)

def membros(g):
    return frozenset(t for t in todos if grupo.get(t) == g)

alvos = [("UBA953", membros("UBA953")),
         ("UBA8828", membros("UBA8828")),
         ("UBA953 + UBA8828", membros("UBA953") | membros("UBA8828")),
         ("Spyradosoma", membros("Spyradosoma")),
         ("CALNBE01", membros("CALNBE01")),
         ("CAMFKE01", membros("CAMFKE01")),
         ("whole family (GTDB)", frozenset(
             t for t in todos if not grupo.get(t, "EXT:").startswith("EXT:")))]

print(f"{'grupo':<24}{'n':>4}  {'monophyletic':<14}{'support (aLRT/UFBoot)':<24}")
print("-" * 70)
for nome, g in alvos:
    if len(g) == 0:
        print(f"{nome:<24}{0:>4}  {'(absent)':<14}")
        continue
    if len(g) == 1:
        print(f"{nome:<24}{1:>4}  {'trivial':<14}")
        continue
    sup = clados.get(g)
    print(f"{nome:<24}{len(g):>4}  {'YES' if g in clados else 'NO':<14}"
          f"{(sup or '-'):<24}")

print("\n=== SISTER GROUP OF EACH BLOCK ===")
for nome, g in alvos:
    if len(g) < 2 or g not in clados:
        continue
    conts = [c for c in clados if g < c]
    if not conts:
        print(f"{nome}: no larger clade (it is at the base)")
        continue
    menor = min(conts, key=len)
    irmao = menor - g
    cnt = Counter(grupo.get(t, "?") for t in irmao)
    print(f"\n{nome} (n={len(g)})  sister to {len(irmao)} leaves, "
          f"support of the parent clade: {clados.get(menor) or '-'}")
    for k, v in cnt.most_common(8):
        print(f"    {v:>3}  {k}")

print("\n=== WHERE THE FAMILY LEAVES FALL, BY GENUS ===")
for g in sorted({v for k, v in grupo.items() if k in todos and not v.startswith("EXT:")}):
    m = membros(g)
    print(f"  {g:<14} n={len(m):>3}  {'monophyletic' if m in clados or len(m)==1 else 'NOT monophyletic'}")

print(f"\ntree copied to {NWK}")
print("\n>>> SCRIPT FINISHED <<<")
