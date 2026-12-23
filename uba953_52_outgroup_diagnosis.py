#!/usr/bin/env python3
"""Are the zero-module outgroup genomes broken annotations, or genuinely reduced?

Nineteen of the 77 outgroup genomes recover fewer than eight complete biosynthetic
modules of 130, and fourteen of those are host-associated -- the very group the
family is compared against. Two readings fit, and they point opposite ways:

  broken    the proteome is truncated, so everything is low: few proteins per Mb,
            few KOs, no modules. The comparison would be an artefact.
  reduced   a real gut symbiont keeps its single-copy markers (hence CheckM >= 90%)
            and loses biosynthesis. Proteins per Mb normal, KOs in the hundreds,
            modules near zero. The comparison would be real, and stronger.

CheckM completeness cannot tell them apart: it scores marker genes, not pathways.
Protein density and KO count can.

Usage:  python3 scripts/uba953_52_outgroup_diagnosis.py [--sufixo _v2]
"""
import glob, gzip, os, re, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
SAIDA = f"{PROJ}/12_biossintese"
SUF = sys.argv[sys.argv.index("--sufixo") + 1] if "--sufixo" in sys.argv else "_v2"
ESPERADO_POR_MB = 900.0        # densidade proteica tipica de bacteria
MIN_MOD = 8


def falha(m):
    sys.exit(f"\n[ERRO] {m}")


tbl = f"{TRAB}/bio/kofam{SUF}.tbl"
tsv = f"{SAIDA}/completude_por_genoma{SUF}.tsv"
for c in (tbl, tsv):
    if not os.path.exists(c):
        falha(f"{c} nao existe; rode o script 21 com --sufixo {SUF}")

# ---------- modulos completos por genoma, da tabela ja escrita ----------
mod100, grupo = defaultdict(int), {}
with open(tsv) as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        a = p[i["accession"]]
        grupo[a] = p[i["grupo"]]
        if float(p[i["completude"]]) >= 99.9:
            mod100[a] += 1

# ---------- KOs distintos por genoma, do tbl ----------
kos = defaultdict(set)
for ln in open(tbl):
    if ln.startswith("#"):
        continue
    c = ln.split()
    if len(c) < 4:
        continue
    m = re.match(r"K\d{5}", c[2]) or re.match(r"K\d{5}", c[3])
    if m:
        kos[c[0].split("|")[0]].add(m.group(0))

# ---------- proteinas e aminoacidos por genoma, dos .faa ----------
def conta_faa(a):
    for cam in (f"{TRAB}/faa/{a}.faa", f"{TRAB}/ext_faa/{a}.faa"):
        if os.path.exists(cam):
            n, aa = 0, 0
            for ln in open(cam):
                if ln.startswith(">"):
                    n += 1
                else:
                    aa += len(ln.strip())
            return n, aa, cam
    return None, None, None

# ---------- tamanho do genoma, do GTDB ----------
tam = {}
if os.path.exists(META):
    with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        j = {c: k for k, c in enumerate(cab)}
        iT = j.get("genome_size")
        iC = j.get("checkm2_completeness", j.get("checkm_completeness"))
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
            if a in grupo:
                try:
                    tam[a] = (float(p[iT]) / 1e6, float(p[iC]))
                except (TypeError, ValueError):
                    pass
else:
    print(f"[aviso] {META} nao encontrado; sigo sem tamanho de genoma\n")

# ---------- veredito ----------
print(f"{'accession':<18}{'grupo':<20}{'Mb':>6}{'ckm':>6}{'prot':>7}"
      f"{'p/Mb':>7}{'KOs':>6}{'mod':>5}  veredito")
linhas, quebrados, reduzidos = [], [], []
for a in sorted(grupo, key=lambda x: (grupo[x], x)):
    n, aa, cam = conta_faa(a)
    mb, ckm = tam.get(a, (None, None))
    k, md = len(kos.get(a, ())), mod100.get(a, 0)
    dens = (n / mb) if (n and mb) else None
    if md >= MIN_MOD:
        ver = "ok"
    elif dens is not None and dens < 0.5 * ESPERADO_POR_MB:
        ver = "QUEBRADO (poucas proteinas para o tamanho)"; quebrados.append(a)
    elif n is None:
        ver = "QUEBRADO (sem .faa)"; quebrados.append(a)
    elif k < 100:
        ver = "QUEBRADO (poucos KOs)"; quebrados.append(a)
    else:
        ver = "REDUZIDO (proteoma normal, biossintese ausente)"; reduzidos.append(a)
    print(f"{a:<18}{grupo[a]:<20}"
          f"{(f'{mb:.2f}' if mb else '-'):>6}{(f'{ckm:.0f}' if ckm else '-'):>6}"
          f"{(n if n is not None else '-'):>7}{(f'{dens:.0f}' if dens else '-'):>7}"
          f"{k:>6}{md:>5}  {ver}")

print(f"\n{len(quebrados)} quebrados, {len(reduzidos)} genuinamente reduzidos")
if reduzidos:
    print("\nREDUZIDOS -- devem FICAR na comparacao; sao o contraste que o artigo quer:")
    for a in reduzidos:
        print(f"   {a:<18}{grupo[a]:<20}{len(kos.get(a, ())):>5} KOs")
if quebrados:
    print("\nQUEBRADOS -- devem SAIR, e a exclusao precisa ser declarada no texto:")
    for a in quebrados:
        print(f"   {a:<18}{grupo[a]:<20}{len(kos.get(a, ())):>5} KOs")

# ---------- medias por grupo, so com o que presta ----------
print("\n=== completude media por grupo, excluindo os quebrados ===")
vals = defaultdict(list)
with open(tsv) as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
    porg = defaultdict(lambda: defaultdict(list))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        a = p[i["accession"]]
        if a in quebrados:
            continue
        porg[(p[i["grupo"]], p[i["categoria"]])][a].append(float(p[i["completude"]]))
print(f"{'grupo':<20}{'categoria':<12}{'n':>4}{'media %':>10}")
for (g, cat) in sorted(porg):
    por_genoma = [sum(v) / len(v) for v in porg[(g, cat)].values()]
    if por_genoma:
        print(f"{g:<20}{cat:<12}{len(por_genoma):>4}"
              f"{sum(por_genoma) / len(por_genoma):>10.1f}")
print("\n>>> SCRIPT FINISHED <<<")
