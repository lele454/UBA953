#!/usr/bin/env python3
"""Gathers the data for the three panels of Figure 2 into one compact summary.

  a) tree collapsed by clade, with support on the backbone nodes
  b) habitat composition per clade
  c) AAI matrix between the five genera

Its own Newick parser, because this one has to keep the INTERNAL LABELS, which
is where IQ-TREE writes SH-aLRT/UFboot. The parser of script 24 was written for
distance and does not preserve them.
"""
import os, sys, glob, re
from collections import defaultdict

BASE  = os.path.expanduser("~/uba953")
TREE  = "/var/tmp/uba953tree/uba953_scg.treefile"
CENSO = f"{BASE}/02_habitat/censo_por_genoma.tsv"
SAIDA = f"{BASE}/20_figuras/fig2_dados.tsv"
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
NOVO  = {"UBA953": "Iasonosoma", "UBA8828": "Tiphysoma"}


def falha(m):
    print(f"\n[ERROR] {m}", file=sys.stderr); sys.exit(1)

def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    return m.group(1) if m else x.strip()


# ------------------------------------------------- Newick with internal labels
class No:
    __slots__ = ("filhos", "rotulo", "pai")
    def __init__(self):
        self.filhos, self.rotulo, self.pai = [], "", None

def ler_newick(txt):
    txt = txt.strip().rstrip(";")
    i = 0
    def parse():
        nonlocal i
        no = No()
        if txt[i] == "(":
            i += 1
            while True:
                f = parse(); f.pai = no; no.filhos.append(f)
                if txt[i] == ",":
                    i += 1
                elif txt[i] == ")":
                    i += 1; break
                else:
                    falha(f"malformed Newick near {txt[max(0,i-30):i+10]!r}")
        j = i
        while i < len(txt) and txt[i] not in ",():":
            i += 1
        no.rotulo = txt[j:i].strip().strip("'\"")
        if i < len(txt) and txt[i] == ":":
            i += 1
            while i < len(txt) and txt[i] not in ",()":
                i += 1
        return no
    return parse()

def folhas_de(no):
    if not no.filhos:
        return [no]
    out = []
    for f in no.filhos:
        out.extend(folhas_de(f))
    return out

def todos(no):
    yield no
    for f in no.filhos:
        yield from todos(f)


if not os.path.exists(TREE):
    falha(f"{TREE} does not exist")
raiz = ler_newick(open(TREE).read())

clado = {}
if not os.path.exists(CENSO):
    falha(f"{CENSO} does not exist")
with open(CENSO, errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    ia, ic = cab.index("accession"), cab.index("genero")
    ih = cab.index("habitat") if "habitat" in cab else None
    hab = {}
    for linha in fh:
        p = linha.rstrip("\n").split("\t")
        if len(p) > max(ia, ic):
            g = p[ic].strip().replace("g__", "")
            a = canon(p[ia].strip())
            if g in ORDEM:
                clado[a] = g
                if ih is not None and len(p) > ih:
                    hab[a] = p[ih].strip()

fls = folhas_de(raiz)
cat = {f: clado.get(canon(f.rotulo), "EXT") for f in fls}
cont = defaultdict(int)
for f in fls:
    cont[cat[f]] += 1
print(f"tree: {len(fls)} folhas  " + "  ".join(f"{k}={cont[k]}" for k in ORDEM + ["EXT"]))

alvos = {
    "familia (5 generos)":            set(ORDEM),
    "bloco aquatico":                 {"UBA8828", "UBA953"},
    "CAMFKE01 + aquatico":            {"CAMFKE01", "UBA8828", "UBA953"},
    "CALNBE01 + CAMFKE01 + aquatico": {"CALNBE01", "CAMFKE01", "UBA8828", "UBA953"},
    **{f"genus {g}": {g} for g in ORDEM},
}

print("\n=== support at the backbone nodes (SH-aLRT/UFboot) ===")
linhas_saida = []
for nome, alvo in alvos.items():
    achou = None
    for no in todos(raiz):
        if not no.filhos:
            continue
        cs = {cat[f] for f in folhas_de(no)}
        if cs == alvo:
            achou = no; break
    if achou is None:
        print(f"  {nome:<34} is NOT a clade in this tree")
        linhas_saida.append((nome, "nao monofiletico", ""))
    else:
        n = len(folhas_de(achou))
        print(f"  {nome:<34} {n:>4} folhas   suporte = {achou.rotulo or '(root/no label)'}")
        linhas_saida.append((nome, str(n), achou.rotulo))

if any(x[1] == "nao monofiletico" for x in linhas_saida):
    print("\n  [warning] some target is not a clade; check before drawing")

print("\n=== habitat per clade (census) ===")
for g in ORDEM:
    hs = defaultdict(int)
    for a, c in clado.items():
        if c == g:
            hs[hab.get(a, "no code")] += 1
    rot = NOVO.get(g, g)
    print(f"  {rot:<14} " + "  ".join(f"{k}={v}" for k, v in
                                      sorted(hs.items(), key=lambda x: -x[1])[:5]))

print("\n=== looking for the AAI matrix ===")
cands = [c for c in glob.glob(f"{BASE}/**/*.tsv", recursive=True)
         + glob.glob(f"{BASE}/**/*.txt", recursive=True)
         if re.search(r"aai", os.path.basename(c), re.I)]
if not cands:
    print("  no file with 'aai' in its name under ~/uba953")
    print("  tell me where the matrix is and I will adjust")
else:
    for c in cands:
        n = sum(1 for _ in open(c, errors="replace"))
        print(f"  {c}  ({n} lines)")
        with open(c, errors="replace") as fh:
            for k, linha in enumerate(fh):
                if k > 2:
                    break
                print(f"      {linha.rstrip()[:110]}")

os.makedirs(f"{BASE}/20_figuras", exist_ok=True)
with open(SAIDA, "w") as fh:
    fh.write("alvo\tfolhas\tsuporte\n")
    for a, b, c in linhas_saida:
        fh.write(f"{a}\t{b}\t{c}\n")
print(f"\nescrito {SAIDA}")
print("\n>>> SCRIPT FINISHED <<<")
