#!/usr/bin/env python3
"""Re-run the motility and competition searches over the corrected outgroup, and
redraw Figure 4.

Scripts 29 and 34 both read {TRAB}/bio/proteomas.faa, the combined proteome that
script 21 writes. Script 21 was run with --sufixo _v2, so it wrote
proteomas_v2.faa and left proteomas.faa holding the old 37 genomes. On top of
that, both scripts skip their hmmsearch when the .tbl is already there: script 34
keeps a single combined kos.tbl, so an old one makes it reuse the old answer with
no warning at all.

So two things have to happen before they run: the corrected proteome takes the
canonical name, and the stale tables move out of the way. This script does both,
keeping the old files, then runs 29, 34 and figure4.

The searches are hmmsearch over ~240k proteins. Expect this to take a while.

Usage:
    python3 scripts/uba953_55_rerun_figure4.py             # check, then run
    python3 scripts/uba953_55_rerun_figure4.py --so-checa  # check only
"""
import os, re, shutil, subprocess, sys
from collections import Counter

PROJ = os.path.expanduser("~/uba953")
TRAB = "/var/tmp/uba953_anot"
AQUI = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(AQUI)
SO_CHECA = "--so-checa" in sys.argv

CANON = f"{TRAB}/bio/proteomas.faa"
NOVO = f"{TRAB}/bio/proteomas_v2.faa"
RESERVA = f"{TRAB}/bio/proteomas_pre77.faa"
ONDE = [AQUI, os.path.join(REPO, "scripts"), os.path.join(REPO, "figures"),
        os.path.expanduser("~/Downloads"), f"{PROJ}/scripts", f"{PROJ}/figures"]


def falha(m):
    sys.exit(f"\n[PARE] {m}\n")


def acha_script(nome):
    for d in ONDE:
        c = os.path.join(d, nome)
        if os.path.exists(c):
            return c
    return None


def genomas_no_faa(caminho):
    """Script 21 writes headers as >ACCESSION|protein, so the accession is the
    part before the first bar."""
    acc, n = set(), 0
    with open(caminho) as fh:
        for ln in fh:
            if ln.startswith(">"):
                n += 1
                acc.add(ln[1:].split("|")[0])
    return acc, n


# ------------------------------------------------------------- 1. preflight
print("=== checagem ===")
if not os.path.isdir(PROJ) or not os.listdir(PROJ):
    falha(f"{PROJ} vazio ou ausente. O HD externo esta montado?")
print(f"ok   {PROJ} montado")

if not os.path.exists(NOVO):
    falha(f"{NOVO} nao existe. Rode primeiro:\n"
          f"       python3 {AQUI}/uba953_21_biosynthesis.py --sufixo _v2")
acc_novo, n_novo = genomas_no_faa(NOVO)
print(f"ok   {NOVO}")
print(f"     {len(acc_novo)} genomas, {n_novo} proteinas")
if len(acc_novo) < 80:
    falha(f"so {len(acc_novo)} genomas nesse proteoma; esperava ~100. "
          "Parece ser a versao antiga.")

if os.path.exists(CANON):
    acc_velho, n_velho = genomas_no_faa(CANON)
    print(f"     {os.path.basename(CANON)} atual tem {len(acc_velho)} genomas, "
          f"{n_velho} proteinas")
    if acc_velho == acc_novo:
        print("     os dois sao iguais; nada a trocar")
else:
    acc_velho = None
    print(f"     {os.path.basename(CANON)} nao existe ainda")

PRECISA = ["uba953_29_motility.py", "uba953_34_competition.py", "figure4.py"]
caminhos, faltando = {}, []
for n in PRECISA:
    c = acha_script(n)
    caminhos[n] = c
    if not c:
        faltando.append(n)
if faltando:
    falha("nao encontrei: " + ", ".join(faltando) + "\n"
          "       Procurei em:\n" + "".join(f"         {d}\n" for d in ONDE))
print("ok   os tres scripts foram localizados")
for n in PRECISA:
    print(f"       {n:<26}{caminhos[n]}")

# Tabelas antigas que fariam os scripts 29 e 34 pular a busca. O escopo e
# estreito de proposito: a pasta competicao/ guarda tambem defesa.tbl (script
# 35) e defesa_pfam.tbl (script 36), que esta cadeia nao regenera. Move-las
# invalidaria o cache de analises que ninguem aqui refaz.
velhas = []
d = f"{TRAB}/motilidade"                      # tudo nesta pasta e do script 29
if os.path.isdir(d):
    velhas += [os.path.join(d, x) for x in sorted(os.listdir(d))
               if x.endswith(".tbl")]
alvo = f"{TRAB}/competicao/kos.tbl"           # do script 34, e so esta
if os.path.exists(alvo):
    velhas.append(alvo)
print(f"ok   {len(velhas)} tabela(s) dos scripts 29 e 34 encontradas"
      + (" (serao movidas, nao apagadas)" if velhas else ""))
for x in velhas:
    print(f"       {x}")

# As tabelas dos outros scripts ficam, mas estao igualmente desatualizadas.
alheias = [os.path.join(f"{TRAB}/competicao", x)
           for x in sorted(os.listdir(f"{TRAB}/competicao"))
           if x.endswith(".tbl") and x != "kos.tbl"] \
    if os.path.isdir(f"{TRAB}/competicao") else []
if alheias:
    print(f"aviso  {len(alheias)} tabela(s) de OUTROS scripts ficam como estao,")
    print("       e foram construidas sobre os 37 genomas antigos. Se as analises")
    print("       que as usam entrarem no artigo, precisam do mesmo tratamento:")
    for x in alheias:
        print(f"         {x}")

if SO_CHECA:
    print("\n--so-checa: nada foi alterado.")
    sys.exit(0)

# --------------------------------------------------- 2. install, move caches
print("\n=== preparando ===")
if os.path.exists(CANON) and acc_velho != acc_novo:
    if not os.path.exists(RESERVA):
        shutil.copy2(CANON, RESERVA)
        print(f"ok   antigo guardado em {RESERVA}")
    else:
        print(f"ok   {RESERVA} ja existe; mantido")
if acc_velho != acc_novo:
    shutil.copy2(NOVO, CANON)
    print(f"ok   {os.path.basename(NOVO)} -> {os.path.basename(CANON)}")

movidas = 0
for v in velhas:
    destino = v + ".pre77"
    if not os.path.exists(destino):
        shutil.move(v, destino); movidas += 1
    else:
        os.remove(v)
print(f"ok   {movidas} tabela(s) movidas para .pre77; a busca vai refazer")

# -------------------------------------------------------------- 3. the chain
etapas = [("motilidade (hmmsearch)", [sys.executable, caminhos["uba953_29_motility.py"]]),
          ("competicao (hmmsearch)", [sys.executable, caminhos["uba953_34_competition.py"]]),
          ("Figura 4", [sys.executable, caminhos["figure4.py"]])]
for rot, cmd in etapas:
    print(f"\n=== {rot} ===")
    r = subprocess.run(cmd, cwd=f"{PROJ}/20_figuras")
    if r.returncode != 0:
        falha(f"'{rot}' terminou com codigo {r.returncode}. A cadeia parou aqui.\n"
              f"       Para voltar ao proteoma antigo: cp {RESERVA} {CANON}")
    print(f"ok   {rot}")

# ------------------------------------------------------------- 4. what moved
print("\n" + "=" * 60)
tsv = f"{PROJ}/16_motilidade/motilidade_por_genoma.tsv"
if os.path.exists(tsv):
    with open(tsv) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        # O TSV e formato longo, varias linhas por genoma: conta acessoes
        # distintas, nao linhas. Contar linhas aqui dava "2094 genomas".
        porgrupo = {}
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            grp = p[i["grupo"]] if "grupo" in i else "?"
            acc = p[i["accession"]] if "accession" in i else p[0]
            porgrupo.setdefault(grp, set()).add(acc)
    g = Counter({k: len(v) for k, v in porgrupo.items()})
    ext = sum(v for k, v in g.items() if k.startswith("EXT"))
    print(f"motilidade: {sum(g.values())} genomas distintos, {ext} externos")
    for k in sorted(g, key=lambda x: -g[x]):
        print(f"   {k:<26}{g[k]:>4}")
    print("\nO texto da Figura 4 no manuscrito ainda fala em 14 genomas externos,")
    print("7 com o aparato completo e 7 sem nenhum. Esses numeros mudam agora:")
    print("procure 'entre os 14 genomas externos' nos Resultados.")
print("\n>>> SCRIPT FINISHED <<<")
