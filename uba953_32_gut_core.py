#!/usr/bin/env python3
"""Families shared by the three gut clades: ancestral or acquired?"""
import gzip, os, re, subprocess, sys
from collections import defaultdict, Counter

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
PFAM = "/home/mestre-leandro/db/pfam/Pfam-A.hmm"
SAIDA = f"{PROJ}/17_nucleo_intestinal"
diamond = "/home/mestre-leandro/Downloads/uba953_bin/diamond"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(SAIDA, exist_ok=True)

GUT = ["Spyradosoma", "CALNBE01", "CAMFKE01"]
AQUA = ["UBA953", "UBA8828"]
MIN_GUT, MAX_AQUA = 0.50, 0.15

# ---------- clades of the HQ genomes ----------
def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

clado = {}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz", "rt",
               encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    iC = i.get("checkm2_completeness", i.get("checkm_completeness"))
    iX = i.get("checkm2_contamination", i.get("checkm_contamination"))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        c, x = f(p[iC]), f(p[iX])
        if not c or c < 90 or (x or 0) > 5:
            continue
        a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        clado[a] = dict(y.split("__", 1)
                        for y in p[i["gtdb_taxonomy"]].split(";")).get("g", "?")

membros = defaultdict(set)
for ln in open(f"{TRAB}/clust_cluster.tsv"):
    rep, mem = ln.rstrip("\n").split("\t")
    membros[rep].add(mem.split("|")[0])

porclado = {g: [a for a, v in clado.items() if v == g] for g in GUT + AQUA}
for g, gs in porclado.items():
    print(f"  {g:<14}{len(gs):>4} genomes")

sel = []
for rep, s in membros.items():
    fg = {g: len(s & set(porclado[g])) / max(len(porclado[g]), 1) for g in GUT}
    na = sum(len(s & set(porclado[g])) for g in AQUA)
    ta = sum(len(porclado[g]) for g in AQUA)
    fa = na / max(ta, 1)
    if all(fg[g] >= MIN_GUT for g in GUT) and fa <= MAX_AQUA:
        sel.append((rep, fg, fa))
print(f"\n{len(sel)} families present in >={int(MIN_GUT*100)}% of each clade "
      f"intestinal e <={int(MAX_AQUA*100)}% of the aquatic ones")
if not sel:
    sys.exit("no family passed the filter; loosen MIN_GUT")

# ---------- representative sequences ----------
alvos = {r for r, _, _ in sel}
fa_sel = f"{TRAB}/nucleo_gut.faa"
mantem = False
with open(fa_sel, "w") as out:
    for ln in open(f"{TRAB}/clust_rep_seq.fasta"):
        if ln.startswith(">"):
            mantem = ln[1:].split()[0] in alvos
        if mantem:
            out.write(ln if ln.startswith(">") else ln.replace("*", ""))

# ---------- ancestral ou adquirida? ----------
tab = f"{TRAB}/nucleo_gut_vs_ext.tsv"
print("\nsearching against the 77 outgroup Opitutales...", flush=True)
subprocess.run([diamond, "blastp", "-q", fa_sel, "-d",
                f"{TRAB}/externos_prot.dmnd", "-o", tab, "--outfmt", "6",
                "qseqid", "sseqid", "pident", "--max-target-seqs", "1",
                "--evalue", "1e-5", "--query-cover", "50", "--sensitive",
                "-p", "8", "--quiet"], check=True)
ident = {}
for ln in open(tab):
    p = ln.split("\t")
    if p[0] not in ident:
        ident[p[0]] = float(p[2])
anc = [r for r in alvos if r in ident]
adq = [r for r in alvos if r not in ident]
ids = sorted(ident.values())
print(f"  with an outgroup homolog (ancestral, lost in the aquatic clades): {len(anc)}"
      f"   median identity {ids[len(ids)//2] if ids else 0:.1f}%")
print(f"  with no outgroup homolog (candidate gut acquisition): {len(adq)}")

# ---------- anotacao ----------
anotado = {}
cam = f"{PROJ}/11_funcao/representantes_anotados.tsv"
if os.path.exists(cam):
    for ln in open(cam):
        if ln.startswith("representante"):
            continue
        c = (ln.rstrip("\n").split("\t") + [""] * 6)[:6]
        anotado[c[0]] = {"KO": c[2], "nome": c[3], "Pfam": c[4], "CAZy": c[5]}

falta = [r for r in alvos if r not in anotado]
if falta:
    print(f"\nanotando {len(falta)} representatives with no prior Pfam...", flush=True)
    fa2 = f"{TRAB}/nucleo_gut_falta.faa"
    mantem = False
    with open(fa2, "w") as out:
        for ln in open(fa_sel):
            if ln.startswith(">"):
                mantem = ln[1:].split()[0] in set(falta)
            if mantem:
                out.write(ln)
    dom = f"{TRAB}/nucleo_gut_pfam.domtbl"
    r = subprocess.run([f"{ENV}/hmmsearch", "--domtblout", dom, "--cpu", "8",
                        "--cut_ga", PFAM, fa2], env=amb,
                       stdout=subprocess.DEVNULL)
    if r.returncode == 0:
        melhor = {}
        for ln in open(dom):
            if ln.startswith("#"):
                continue
            c = ln.split()
            if len(c) < 23:
                continue
            ev = float(c[6])
            if c[0] not in melhor or ev < melhor[c[0]][1]:
                melhor[c[0]] = (c[3], ev)
        for k, v in melhor.items():
            anotado.setdefault(k, {"KO": "", "nome": "", "Pfam": "", "CAZy": ""})
            anotado[k]["Pfam"] = v[0]

for rot, conj in (("ANCESTRAL (lost in the aquatic clades)", anc),
                  ("CANDIDATAS A AQUISICAO INTESTINAL", adq)):
    cnt = Counter(anotado.get(r, {}).get("Pfam", "") for r in conj)
    cnt.pop("", None)
    print(f"\n=== {rot}: {len(conj)} families, "
          f"{sum(cnt.values())} with Pfam ===")
    for d, n in cnt.most_common(15):
        print(f"  {n:>3}  {d}")
    cz = Counter(re.sub(r'\.hmm$', '', anotado.get(r, {}).get("CAZy", ""))
                 for r in conj)
    cz.pop("", None)
    if cz:
        print("  CAZy: " + "  ".join(f"{k} ({v})" for k, v in cz.most_common(10)))

with open(f"{SAIDA}/nucleo_intestinal.tsv", "w") as out:
    out.write("representante\torigem\tident_externo\tfreq_Spyradosoma"
              "\tfreq_CALNBE01\tfreq_CAMFKE01\tfreq_aquaticos\tPfam\tKO\tCAZy\n")
    for rep, fg, fa in sel:
        a = anotado.get(rep, {})
        out.write(f"{rep}\t{'ancestral' if rep in ident else 'aquisicao'}"
                  f"\t{ident.get(rep, 0):.1f}\t{fg['Spyradosoma']:.2f}"
                  f"\t{fg['CALNBE01']:.2f}\t{fg['CAMFKE01']:.2f}\t{fa:.2f}"
                  f"\t{a.get('Pfam','')}\t{a.get('KO','')}\t{a.get('CAZy','')}\n")
print(f"\ntable: {SAIDA}/nucleo_intestinal.tsv")
print("\n>>> SCRIPT FINISHED <<<")
