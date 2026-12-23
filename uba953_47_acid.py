#!/usr/bin/env python3
"""Defence against low pH in the clades of the family and in the 77 outgroups.

Question: do the gut lineages carry acid-resistance systems, as would be needed
to cross a living stomach?

The acid barrier is not universal across the three hosts of this family: in the
ruminant the rumen comes before the abomasum, termite gut is alkaline in several
compartments, and a good part of fishes are agastric. So the ABSENCE of defence
is as informative as its presence -- it would indicate entry by routes that do
not pass through a stomach.

The KOs are chosen by name over the complete KEGG list, not typed from memory: a
KO number recalled from memory is a source of silent error.
Controls: F-type ATPase and ribosomal proteins, which should stay flat.
"""
import os, sys, glob, re, subprocess, urllib.request
from collections import defaultdict

BASE   = os.path.expanduser("~/uba953")
SAIDA  = f"{BASE}/16_acido"
TMP    = "/var/tmp/uba953_anot/acido"
PERFIS = os.path.expanduser("~/db/kofam/profiles")
FAA    = "/var/tmp/uba953_anot/ader/familia.faa"
EXT    = "/var/tmp/uba953_anot/ader/externos.faa"
CENSO  = f"{BASE}/02_habitat/censo_por_genoma.tsv"
ORDEM  = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
THREADS = max(1, (os.cpu_count() or 2) - 2)

GRUPOS = [
    ("descarboxilase de aminoacido", [
        r"glutamate decarboxylase", r"arginine decarboxylase",
        r"lysine decarboxylase", r"ornithine decarboxylase"]),
    ("antiportador acoplado", [
        r"glutamate:gamma-aminobutyrate antiporter", r"gaba antiporter",
        r"arginine:agmatine antiporter", r"lysine:cadaverine antiporter",
        r"putrescine.*ornithine antiporter", r"amino acid antiporter"]),
    ("urease", [r"\burease\b"]),
    ("deiminase de arginina", [
        r"arginine deiminase", r"carbamate kinase",
        r"ornithine carbamoyltransferase"]),
    ("membrana", [r"cyclopropane-fatty-acyl-phospholipid synthase"]),
    ("CONTROLE ATPase F", [r"F-type H\+-transporting ATPase subunit (alpha|beta)"]),
    ("CONTROLE ribossomal", [r"^large subunit ribosomal protein L[0-9]+$",
                             r"^small subunit ribosomal protein S[0-9]+$"]),
]


def falha(msg):
    print(f"\n[ERROR] {msg}", file=sys.stderr); sys.exit(1)


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    return m.group(1) if m else x.strip()


os.makedirs(SAIDA, exist_ok=True); os.makedirs(TMP, exist_ok=True)

# ---- KO list
lista = f"{TMP}/ko_list.txt"
if not os.path.exists(lista) or os.path.getsize(lista) < 10000:
    print("downloading the KEGG KO list...")
    urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", lista)
ko_desc = {}
for linha in open(lista, errors="replace"):
    p = linha.rstrip("\n").split("\t")
    if len(p) >= 2:
        ko_desc[p[0].replace("ko:", "")] = p[1]
print(f"{len(ko_desc)} KOs in the list")

pats = [(g, [re.compile(p, re.I) for p in ps]) for g, ps in GRUPOS]
grupo_de = {}
for ko, desc in ko_desc.items():
    # a descricao traz "nome; definicao"
    alvo = desc.split(";", 1)[-1].strip() if ";" in desc else desc
    for g, ps in pats:
        if any(p.search(alvo) for p in ps):
            grupo_de[ko] = g
            break

print(f"\n=== {len(grupo_de)} KO selecionados ===")
por_g = defaultdict(list)
for ko, g in grupo_de.items():
    por_g[g].append(ko)
for g, _ in GRUPOS:
    kos = sorted(por_g.get(g, []))
    print(f"  {g}: {len(kos)}")
    for ko in kos[:6]:
        print(f"      {ko}  {ko_desc[ko][:66]}")
    if len(kos) > 6:
        print(f"      ... e mais {len(kos)-6}")
if not grupo_de:
    falha("no KO selected; revise the keywords")

# ---- perfis
if not os.path.isdir(PERFIS):
    falha(f"KOfam profiles not found at {PERFIS}")
hmm = f"{TMP}/acido.hmm"
if not os.path.exists(hmm) or os.path.getsize(hmm) == 0:
    achados, faltam = [], []
    for ko in sorted(grupo_de):
        p = f"{PERFIS}/{ko}.hmm"
        (achados if os.path.exists(p) else faltam).append(p if os.path.exists(p) else ko)
    print(f"\nperfis presentes: {len(achados)}; ausentes: {len(faltam)}")
    with open(hmm, "wb") as out:
        for p in achados:
            out.write(open(p, "rb").read())
print(f"HMMs em {hmm} ({os.path.getsize(hmm)/1e6:.1f} MB)")

for rot, entrada, dom in (("familia", FAA, f"{TMP}/familia.domtbl"),
                          ("outgroup", EXT, f"{TMP}/externos.domtbl")):
    if not os.path.exists(entrada):
        falha(f"{entrada} does not exist; run script 39 first")
    if os.path.exists(dom) and os.path.getsize(dom) > 0:
        print(f"{rot}: domtbl already exists"); continue
    print(f"hmmsearch em {rot} com {THREADS} threads...")
    r = subprocess.run(["hmmsearch", "-E", "1e-5", "--cpu", str(THREADS),
                        "--domtblout", dom, "-o", "/dev/null", hmm, entrada],
                       capture_output=True, text=True)
    if r.returncode != 0:
        falha(f"hmmsearch em {rot} falhou: {r.stderr[-700:]}")

# ---- counting
clado = {}
with open(CENSO, errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    ia, ic = cab.index("accession"), cab.index("genero")
    for linha in fh:
        p = linha.rstrip("\n").split("\t")
        if len(p) > max(ia, ic):
            g = p[ic].strip().replace("g__", "")
            if g in ORDEM:
                clado[canon(p[ia].strip())] = g

def conta(dom):
    vis = defaultdict(set)
    for linha in open(dom, errors="replace"):
        if linha.startswith("#"):
            continue
        p = linha.split()
        if len(p) < 4:
            continue
        ko = p[3].replace(".hmm", "")
        if ko in grupo_de:
            vis[(canon(p[0].split("|", 1)[0]), grupo_de[ko])].add(p[0])
    return {k: len(v) for k, v in vis.items()}

cf, ce = conta(f"{TMP}/familia.domtbl"), conta(f"{TMP}/externos.domtbl")
gen = defaultdict(list)
for cam in glob.glob("/var/tmp/uba953_anot/faa/*.faa"):
    a = canon(os.path.basename(cam))
    if a in clado:
        gen[clado[a]].append(a)
ext = [canon(os.path.basename(c))
       for c in glob.glob("/var/tmp/uba953_anot/ext_faa/*.faa")]

print(f"\n=== proteins per genome (mean) ===")
print(f"{'grupo':<30}" + "".join(f"{c[:10]:>11}" for c in ORDEM) + f"{'outgroup':>11}")
for g, _ in GRUPOS:
    linha = f"{g[:29]:<30}"
    for c in ORDEM:
        v = [cf.get((a, g), 0) for a in gen[c]]
        linha += f"{(sum(v)/len(v) if v else float('nan')):>11.2f}"
    v = [ce.get((a, g), 0) for a in ext]
    linha += f"{(sum(v)/len(v) if v else float('nan')):>11.2f}"
    print(linha)
print(f"\n n: " + "  ".join(f"{c}={len(gen[c])}" for c in ORDEM) + f"  outgroup={len(ext)}")
print("\n  Reading: if the decarboxylases and antiporters give zero in the family\n"
      "  AND zero in the gut outgroups, the family is no exception and entry happened\n"
      "  by a stomach-free route. If the gut outgroups have them and we do not, same,\n"
      "  with more force. If we do have them, it is acquisition and changes the picture.")
print("\n>>> SCRIPT FINISHED <<<")
