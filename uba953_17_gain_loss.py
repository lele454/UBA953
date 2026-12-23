#!/usr/bin/env python3
"""Are the exclusive families a recent gain, or a loss from the ancestor?"""
import glob, os, subprocess, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
SAIDA = f"{PROJ}/10_pangenoma"
diamond = "/home/mestre-leandro/Downloads/uba953_bin/diamond"
AGUA = {"UBA953", "UBA8828"}

# ---------- exclusive families ----------
classe = {}
for ln in open(f"{SAIDA}/familias_diferenciais.tsv"):
    if ln.startswith("representante"):
        continue
    p = ln.rstrip("\n").split("\t")
    if p[7] in ("exclusiva_agua", "exclusiva_hosp"):
        classe[p[0]] = p[7]
print(f"{len(classe)} exclusive families "
      f"({sum(1 for v in classe.values() if v=='exclusiva_agua')} fresh, "
      f"{sum(1 for v in classe.values() if v=='exclusiva_hosp')} host)")

# ---------- composition per genus ----------
import gzip
clado = {}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz", "rt",
               encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        tax = dict(y.split("__", 1) for y in p[i["gtdb_taxonomy"]].split(";"))
        clado[acc] = tax.get("g", "?")

membros, copias = defaultdict(set), defaultdict(lambda: defaultdict(int))
for ln in open(f"{TRAB}/clust_cluster.tsv"):
    rep, mem = ln.rstrip("\n").split("\t")
    a = mem.split("|")[0]
    membros[rep].add(a); copias[rep][a] += 1

print("\n=== ARE THE FRESHWATER-EXCLUSIVE FAMILIES IN BOTH GENERA? ===")
nos_dois = so953 = so8828 = 0
for r, c in classe.items():
    if c != "exclusiva_agua":
        continue
    gs = {clado.get(a, "?") for a in membros[r]} & AGUA
    if gs == AGUA:
        nos_dois += 1
    elif gs == {"UBA953"}:
        so953 += 1
    elif gs == {"UBA8828"}:
        so8828 += 1
print(f"  in UBA953 and UBA8828: {nos_dois}   (a single event on the clade stem)")
print(f"  only in UBA953:        {so953}")
print(f"  only in UBA8828:       {so8828}")

# ---------- outgroup database ----------
dmnd = f"{TRAB}/externos_prot.dmnd"
if not os.path.exists(dmnd):
    faas = sorted(glob.glob(f"{TRAB}/ext_faa/*.faa"))
    if not faas:
        sys.exit(f"no outgroup proteins at {TRAB}/ext_faa/")
    print(f"\nbuilding database with {len(faas)} outgroup genomes...")
    with open(f"{TRAB}/externos_prot.faa", "w") as out:
        for k, c in enumerate(faas):
            for ln in open(c):
                out.write(f">g{k}_{ln[1:]}" if ln.startswith(">") else
                          ln.replace("*", ""))
    subprocess.run([diamond, "makedb", "--in", f"{TRAB}/externos_prot.faa",
                    "-d", dmnd, "--quiet"], check=True)

# ---------- search ----------
tab = f"{TRAB}/exclusivas_vs_externos.tsv"
alvo = f"{TRAB}/exclusivas.faa"
mantem = False
with open(alvo, "w") as out:
    for ln in open(f"{SAIDA}/representantes_diferenciais.faa"):
        if ln.startswith(">"):
            mantem = ln[1:].split()[0] in classe
        if mantem:
            out.write(ln)

print("running diamond blastp (sensitive)...")
subprocess.run([diamond, "blastp", "-q", alvo, "-d", dmnd, "-o", tab,
                "--outfmt", "6", "qseqid", "sseqid", "pident", "evalue",
                "--max-target-seqs", "1", "--evalue", "1e-5",
                "--query-cover", "50", "--sensitive", "-p", "8", "--quiet"],
               check=True)

achou, ident = set(), {}
for ln in open(tab):
    p = ln.split("\t")
    if p[0] not in achou:
        achou.add(p[0]); ident[p[0]] = float(p[2])

print("\n=== PRESENCE IN THE OUTGROUPS ===")
print(f"{'classe':<18}{'n':>5}{'with homolog':>15}{'%':>8}{'median ident.':>17}")
for c in ("exclusiva_agua", "exclusiva_hosp"):
    rs = [r for r, v in classe.items() if v == c]
    h = [r for r in rs if r in achou]
    ids = sorted(ident[r] for r in h)
    med = ids[len(ids)//2] if ids else 0
    print(f"{c:<18}{len(rs):>5}{len(h):>15}{100*len(h)/max(len(rs),1):>7.1f}%"
          f"{med:>16.1f}%")

with open(f"{SAIDA}/exclusivas_origem.tsv", "w") as out:
    out.write("representante\tclasse\thomologo_externo\tident_pct\torigem\n")
    for r, c in sorted(classe.items()):
        tem = r in achou
        if c == "exclusiva_agua":
            org = "ancestral_perdida_no_hospedeiro" if tem else "ganho_na_agua_doce"
        else:
            org = "ancestral_perdida_na_agua" if tem else "ganho_no_hospedeiro"
        out.write(f"{r}\t{c}\t{'sim' if tem else 'nao'}"
                  f"\t{ident.get(r, 0):.1f}\t{org}\n")
print(f"\ntable: {SAIDA}/exclusivas_origem.tsv")

# ---------- copy number ----------
ga = [a for a, g in clado.items() if g in AGUA and a in
      {x for s in membros.values() for x in s}]
gh = [a for a, g in clado.items() if g not in AGUA and a in
      {x for s in membros.values() for x in s}]
comp = [r for r, s in membros.items() if len(s) >= 0.95*len(ga+gh)]
if comp and ga and gh:
    pa = sum(sum(copias[r][a] for a in ga)/len(ga) for r in comp)/len(comp)
    ph = sum(sum(copias[r][a] for a in gh)/len(gh) for r in comp)/len(comp)
    print(f"\nmean copies per core family ({len(comp)} families): "
          f"fresh {pa:.3f}  host {ph:.3f}")
print("\n>>> SCRIPT FINISHED <<<")
