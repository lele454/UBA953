#!/usr/bin/env python3
"""Count how many genomes carry each secretion system, and each motility set.

The manuscript states counts of genomes ("23/23 against 12/14", "present in 6 of
the 14 externals"), but scripts 29 and 34 print means per group. This fills the
gap, and it is not a matter of counting rows: competicao_por_genoma.tsv only
writes a row where the KO is PRESENT, so a genome with no T3SS has no T3SS row
at all. The genome universe therefore comes from completude_por_genoma.tsv,
which carries every genome and every module, and absence is computed against it.

Usage:  python3 scripts/uba953_56_secretion_counts.py
"""
import os, sys
from collections import defaultdict

PROJ = os.path.expanduser("~/uba953")
COMP = f"{PROJ}/18_competicao/competicao_por_genoma.tsv"
MOT = f"{PROJ}/16_motilidade/motilidade_por_genoma.tsv"
UNIV = f"{PROJ}/12_biossintese/completude_por_genoma.tsv"
MIN_FLAG = 26        # o vao observado na distribuicao fica entre 5 e 26 KOs
# rpoD e rpoN: fatores sigma gerais que o KEGG lista no modulo de montagem
# flagelar por regularem genes de flagelo em alguns taxons, mas que nao sao
# pecas do flagelo. figure4.py os exclui e o manuscrito declara a exclusao;
# conta-los dava min=1 na familia onde a figura mostra zero.
SIGMA = {"K03086", "K03092"}


def falha(m):
    sys.exit(f"\n[ERRO] {m}\n")


def ler(p):
    if not os.path.exists(p):
        falha(f"{p} nao existe")
    with open(p) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        return [dict(zip(cab, ln.rstrip("\n").split("\t"))) for ln in fh], i


# ---------------------------------------------------- universo de genomas
univ, _ = ler(UNIV)
grupo = {r["accession"]: r["grupo"] for r in univ}
fam = {a for a, g in grupo.items() if not g.startswith("EXT")}
ext = {a for a, g in grupo.items() if g.startswith("EXT")}
print(f"universo: {len(grupo)} genomas  ({len(fam)} da familia, {len(ext)} externos)\n")

# ------------------------------------------------------------- secrecao
sec, _ = ler(COMP)
tem = defaultdict(set)                      # sistema -> genomas com >= 1 gene
for r in sec:
    tem[r["sistema"]].add(r["accession"])

print("=" * 64)
print("SISTEMAS DE SECRECAO: genomas com pelo menos um gene")
print("=" * 64)
print(f"{'sistema':<12}{'familia':>12}{'externos':>12}{'total':>10}")
for s in sorted(tem, key=lambda x: -len(tem[x])):
    nf, ne = len(tem[s] & fam), len(tem[s] & ext)
    print(f"{s:<12}{nf:>5}/{len(fam):<6}{ne:>5}/{len(ext):<6}{nf+ne:>10}")

print("\nnumeros que o manuscrito cita:")
for s in ("T2SS", "T3SS", "Sec/Tat"):
    if s in tem:
        print(f"  {s:<9} familia {len(tem[s] & fam)}/{len(fam)}   "
              f"externos {len(tem[s] & ext)}/{len(ext)}")
    else:
        print(f"  {s:<9} ausente de todos os {len(grupo)} genomas")

# T3SS por habitat do grupo externo: a media sugeria concentracao em hospedeiro
print("\nT3SS no grupo externo, por habitat:")
porhab = defaultdict(set)
for a in ext:
    porhab[grupo[a]].add(a)
for h in sorted(porhab, key=lambda x: -len(porhab[x])):
    n = len(tem.get("T3SS", set()) & porhab[h])
    print(f"  {h:<24}{n:>3}/{len(porhab[h]):<4}"
          + ("  <<<" if n and n / len(porhab[h]) > 0.5 else ""))

# --------------- o clado reduzido confunde a contagem por habitat?
# Os externos de hospedeiro incluem os quinze genomas do clado reduzido, que
# nao sao observacoes independentes. Se os que carregam T3SS forem sobretudo
# eles, o contraste por habitat e um clado so, nao um padrao de habitat.
mod100 = defaultdict(int)
for r in univ:
    if float(r["completude"]) >= 99.9:
        mod100[r["accession"]] += 1
reduz = {a for a in grupo if mod100.get(a, 0) == 0}
hosp = {a for a in ext if "hospedeiro" in grupo[a]}
if reduz and "T3SS" in tem:
    t3 = tem["T3SS"]
    print(f"\n{'=' * 64}")
    print("O CLADO REDUZIDO CONFUNDE O CONTRASTE DE T3SS?")
    print("=" * 64)
    print(f"clado reduzido: {len(reduz)} genomas, "
          f"{len(reduz & hosp)} deles externos de hospedeiro")
    print(f"{'':<28}{'com T3SS':>10}{'sem':>8}")
    for rot, conj in (("hospedeiro, reduzidos", hosp & reduz),
                      ("hospedeiro, nao reduzidos", hosp - reduz)):
        print(f"  {rot:<26}{len(conj & t3):>10}{len(conj - t3):>8}")
    nr = hosp - reduz
    if nr:
        print(f"\nEntre os externos de hospedeiro NAO reduzidos: "
              f"{len(nr & t3)}/{len(nr)} com T3SS")
        print("Se essa fracao se mantiver alta, o contraste por habitat nao e")
        print("efeito do clado reduzido. Se cair, e.")

# -------------------------------------------------------------- motilidade
mot, _ = ler(MOT)
kos = defaultdict(lambda: defaultdict(set))
for r in mot:
    if r["categoria"] in ("flagelo", "quimiotaxia") and r["chave"] not in SIGMA:
        kos[r["categoria"]][r["accession"]].add(r["chave"])

print("\n" + "=" * 64)
print("MOTILIDADE: KOs distintos por genoma")
print("=" * 64)
for cat in ("flagelo", "quimiotaxia"):
    d = kos[cat]
    for rot, conj in (("familia", fam), ("externos", ext)):
        v = sorted(len(d.get(a, ())) for a in conj)
        zero = sum(1 for x in v if x == 0)
        cheio = sum(1 for x in v if x >= MIN_FLAG)
        print(f"{cat:<12}{rot:<10}n={len(v):<4}"
              f"zero={zero:<4}>={MIN_FLAG}:{cheio:<4}"
              f"min={min(v) if v else 0} max={max(v) if v else 0}")
print(f"\n(>= {MIN_FLAG} KOs = aparato completo; o vao observado fica entre 5 e 26)")
print("\n>>> SCRIPT FINISHED <<<")
