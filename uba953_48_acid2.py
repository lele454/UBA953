#!/usr/bin/env python3
"""The other four mechanisms of protection against low pH.

Script 47 screened one mechanism only (decarboxylase with antiporter, urease,
arginine deiminase, cyclopropane). Missing:

  internal buffering        polyamines, glutaminase, glutamine synthetase
  primary proton pumps      V/A-type and P-type ATPase
  cation antiport           Na+/H+, the Mrp system, K+ transport
  impermeabilisation        hopanoids (squalene-hopene cyclase, hpn pathway)
  external matrix           capsular polysaccharide export

The external matrix is already partly measured by PEP-CTERM in scripts 39-42:
Spyradosoma has 28.2 anchoring proteins per genome against 4.6 in Iasonosoma.
Only the capsular part enters here, which that selection did not cover.

Each KO is reported INDIVIDUALLY in the small groups. Summing a group hides
which enzyme carries the signal, which was the error with PEP_exosort_dom and
with ResIII.
"""
import os, sys, glob, re, subprocess, urllib.request
from collections import defaultdict

BASE   = os.path.expanduser("~/uba953")
TMP    = "/var/tmp/uba953_anot/acido"
PERFIS = os.path.expanduser("~/db/kofam/profiles")
FAA    = "/var/tmp/uba953_anot/ader/familia.faa"
EXT    = "/var/tmp/uba953_anot/ader/externos.faa"
CENSO  = f"{BASE}/02_habitat/censo_por_genoma.tsv"
ORDEM  = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
THREADS = max(1, (os.cpu_count() or 2) - 2)

GRUPOS = [
    ("tamponamento interno", [
        r"spermidine synthase", r"agmatinase", r"agmatine deiminase",
        r"S-adenosylmethionine decarboxylase", r"spermine synthase",
        r"\bglutaminase\b", r"glutamate synthase"], True),
    ("bomba primaria de proton", [
        r"V/A-type H\+/Na\+-transporting ATPase",
        r"V-type H\+-transporting ATPase",
        r"H\+-transporting ATPase \[EC:7\.1\.2\.1\]"], True),
    ("antiporte de cation", [
        r"Na\+:H\+ antiporter", r"sodium.hydrogen antiporter",
        r"multicomponent Na\+:H\+ antiporter",
        r"monovalent cation:proton antiporter",
        r"K\+ transporter", r"potassium-transporting ATPase"], True),
    ("impermeabilizacao", [
        r"squalene--?hopene cyclase", r"hopanoid",
        r"cyclopropane-fatty-acyl-phospholipid synthase"], True),
    ("matriz externa capsular", [
        r"polysaccharide export protein", r"capsular polysaccharide",
        r"polysaccharide biosynthesis.*transport", r"\bwza\b", r"\bwzc\b"], True),
    ("CONTROLE ribossomal", [
        r"^large subunit ribosomal protein L[0-9]+$",
        r"^small subunit ribosomal protein S[0-9]+$"], False),
]


def falha(m):
    print(f"\n[ERROR] {m}", file=sys.stderr); sys.exit(1)


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    return m.group(1) if m else x.strip()


os.makedirs(TMP, exist_ok=True)
lista = f"{TMP}/ko_list.txt"
if not os.path.exists(lista) or os.path.getsize(lista) < 10000:
    urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", lista)
ko_desc = {}
for linha in open(lista, errors="replace"):
    p = linha.rstrip("\n").split("\t")
    if len(p) >= 2:
        ko_desc[p[0].replace("ko:", "")] = p[1]

pats = [(g, [re.compile(p, re.I) for p in ps], det) for g, ps, det in GRUPOS]
grupo_de, detalhar = {}, {}
for ko, desc in ko_desc.items():
    alvo = desc.split(";", 1)[-1].strip() if ";" in desc else desc
    for g, ps, det in pats:
        if any(p.search(alvo) for p in ps):
            grupo_de[ko] = g; detalhar[g] = det
            break

print(f"=== {len(grupo_de)} KO selecionados ===")
por_g = defaultdict(list)
for ko, g in grupo_de.items():
    por_g[g].append(ko)
for g, _, _ in GRUPOS:
    kos = sorted(por_g.get(g, []))
    print(f"  {g}: {len(kos)}")
    if detalhar.get(g):
        for ko in kos:
            print(f"      {ko}  {ko_desc[ko][:70]}")
if not grupo_de:
    falha("no KO selected")

hmm = f"{TMP}/acido2.hmm"
if not os.path.exists(hmm) or os.path.getsize(hmm) == 0:
    pres = [f"{PERFIS}/{k}.hmm" for k in sorted(grupo_de)
            if os.path.exists(f"{PERFIS}/{k}.hmm")]
    print(f"\nperfis presentes: {len(pres)} of {len(grupo_de)}")
    if not pres:
        falha(f"no profile at {PERFIS}")
    with open(hmm, "wb") as out:
        for p in pres:
            out.write(open(p, "rb").read())

for rot, entrada, dom in (("familia", FAA, f"{TMP}/fam2.domtbl"),
                          ("outgroup", EXT, f"{TMP}/ext2.domtbl")):
    if os.path.exists(dom) and os.path.getsize(dom) > 0:
        print(f"{rot}: domtbl already exists"); continue
    print(f"hmmsearch em {rot}...")
    r = subprocess.run(["hmmsearch", "-E", "1e-5", "--cpu", str(THREADS),
                        "--domtblout", dom, "-o", "/dev/null", hmm, entrada],
                       capture_output=True, text=True)
    if r.returncode != 0:
        falha(f"hmmsearch em {rot} falhou: {r.stderr[-700:]}")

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

def conta(dom, chave):
    vis = defaultdict(set)
    for linha in open(dom, errors="replace"):
        if linha.startswith("#"):
            continue
        p = linha.split()
        if len(p) < 4:
            continue
        ko = p[3].replace(".hmm", "")
        if ko in grupo_de:
            vis[(canon(p[0].split("|", 1)[0]), chave(ko))].add(p[0])
    return {k: len(v) for k, v in vis.items()}

gen = defaultdict(list)
for cam in glob.glob("/var/tmp/uba953_anot/faa/*.faa"):
    a = canon(os.path.basename(cam))
    if a in clado:
        gen[clado[a]].append(a)
ext = [canon(os.path.basename(c))
       for c in glob.glob("/var/tmp/uba953_anot/ext_faa/*.faa")]

for titulo, chave, itens in (
        ("por grupo", lambda k: grupo_de[k], [g for g, _, _ in GRUPOS]),
        ("per KO", lambda k: k,
         [k for k in sorted(grupo_de) if detalhar.get(grupo_de[k])])):
    cf = conta(f"{TMP}/fam2.domtbl", chave)
    ce = conta(f"{TMP}/ext2.domtbl", chave)
    print(f"\n=== proteins per genome (mean), {titulo} ===")
    print(f"{'':<34}" + "".join(f"{c[:10]:>11}" for c in ORDEM) + f"{'outgroup':>11}")
    for it in itens:
        v_ext = [ce.get((a, it), 0) for a in ext]
        linhas = [[cf.get((a, it), 0) for a in gen[c]] for c in ORDEM]
        if max([max(l) if l else 0 for l in linhas] + [max(v_ext) if v_ext else 0]) == 0:
            continue
        rot = it if titulo == "por grupo" else f"{it} {ko_desc[it].split(';')[0][:16]}"
        linha = f"{rot[:33]:<34}"
        for l in linhas:
            linha += f"{(sum(l)/len(l) if l else float('nan')):>11.2f}"
        linha += f"{(sum(v_ext)/len(v_ext) if v_ext else float('nan')):>11.2f}"
        print(linha)

print(f"\n n: " + "  ".join(f"{c}={len(gen[c])}" for c in ORDEM) + f"  outgroup={len(ext)}")
print("\n>>> SCRIPT FINISHED <<<")
