#!/usr/bin/env python3
"""How many times did extreme genome reduction happen among the outgroup?

Fourteen of the 23 host-associated outgroup genomes are 0.78-1.06 Mb and recover
no complete biosynthetic module, while the other nine are 1.96-4.52 Mb and recover
11-21. The gap between 1.06 and 1.96 Mb is empty. If those fourteen are one clade,
the comparison the paper makes is against ONE reduction event, not fourteen, and
every per-genome test over them is pseudoreplication.

The script derives the reduced set from the data (zero complete modules), maps it
onto the phylogeny, and asks three things:
  - is the set monophyletic?
  - what is the smallest clade containing all of it, and what else is in there?
  - how many state changes does parsimony need, which is the number of independent
    reduction events.

Nothing is hardcoded: change the annotation and the set changes with it.

Usage:  python3 scripts/uba953_53_reduction_events.py [--sufixo _v2] [--arvore CAMINHO]
"""
import glob, gzip, os, re, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
SAIDA = f"{PROJ}/12_biossintese"
SUF = sys.argv[sys.argv.index("--sufixo") + 1] if "--sufixo" in sys.argv else "_v2"
ARV = sys.argv[sys.argv.index("--arvore") + 1] if "--arvore" in sys.argv else None
MAX_MB = 1.2


def falha(m):
    sys.exit(f"\n[ERRO] {m}")


# ---------- parser Newick, copiado verbatim do script 24 ----------
# Copiado em vez de importado porque importar o 24 dispara a analise inteira dele.
def parse(s):
    viz = defaultdict(list); rot = {}; c = [0]

    def novo():
        c[0] += 1
        return f"n{c[0]}"

    def rec(txt):
        txt = txt.strip()
        if not txt.startswith("("):
            v = novo(); rot[v] = txt.split(":")[0].strip().strip("'\"")
            return v
        prof, partes, ini = 0, [], 1
        for k, ch in enumerate(txt):
            if ch == "(":
                prof += 1
            elif ch == ")":
                prof -= 1
                if prof == 0:
                    partes.append(txt[ini:k]); resto = txt[k + 1:]; break
            elif ch == "," and prof == 1:
                partes.append(txt[ini:k]); ini = k + 1
        pai = novo(); rot[pai] = resto.split(":")[0].strip()
        for p in partes:
            f = rec(p)
            try:
                comp = float(p.rsplit(":", 1)[1].split(")")[0]) if ":" in p else 0.0
            except (ValueError, IndexError):
                comp = 0.0
            viz[pai].append((f, comp)); viz[f].append((pai, comp))
        return pai

    rec(s)
    return viz, rot


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    return m.group(1) if m else x.strip()


# ---------- 1. quem e reduzido, derivado dos dados ----------
tsv = f"{SAIDA}/completude_por_genoma{SUF}.tsv"
if not os.path.exists(tsv):
    falha(f"{tsv} nao existe; rode o script 21 com --sufixo {SUF}")

mod100, grupo = defaultdict(int), {}
with open(tsv) as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        a = p[i["accession"]]; grupo[a] = p[i["grupo"]]
        if float(p[i["completude"]]) >= 99.9:
            mod100[a] += 1

tam = {}
if os.path.exists(META):
    with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t"); j = {c: k for k, c in enumerate(cab)}
        iT = j.get("genome_size")
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
            if a in grupo:
                try:
                    tam[a] = float(p[iT]) / 1e6
                except (TypeError, ValueError):
                    pass

reduzidos = {a for a in grupo if mod100.get(a, 0) == 0}
print(f"{len(reduzidos)} genomas com zero modulo completo, de {len(grupo)} anotados")
if not reduzidos:
    falha("nenhum genoma reduzido; nada a testar")
mbs = [tam[a] for a in reduzidos if a in tam]
if mbs:
    print(f"   tamanho: {min(mbs):.2f} a {max(mbs):.2f} Mb")
nao_red = [a for a in grupo if a not in reduzidos and a in tam]
if nao_red:
    print(f"   demais:  {min(tam[a] for a in nao_red):.2f} a "
          f"{max(tam[a] for a in nao_red):.2f} Mb")
porg = defaultdict(int)
for a in reduzidos:
    porg[grupo[a]] += 1
for g in sorted(porg):
    print(f"   {g:<24}{porg[g]:>3}")

# ---------- 2. a arvore ----------
def acha_arvore():
    if ARV:
        return ARV
    cands = []
    for raiz in (PROJ, "/var/tmp/uba953tree", f"{PROJ}/05_filogenia"):
        for pad in ("*.treefile", "*.tree", "*/*.treefile", "*/*.tree"):
            cands += glob.glob(os.path.join(raiz, pad))
    melhor, nmax = None, 0
    for c in sorted(set(cands)):
        try:
            t = open(c).read()
        except OSError:
            continue
        n = len(re.findall(r"GC[AF]_\d+", t))
        if n > nmax:
            melhor, nmax = c, n
    return melhor

arv = acha_arvore()
if not arv:
    falha("nenhuma arvore com acessoes GCA_/GCF_ encontrada; use --arvore CAMINHO")
print(f"\narvore: {arv}")
viz, rot = parse(open(arv).read().strip().rstrip(";"))
pontas = {v: canon(rot[v]) for v in viz if len(viz[v]) == 1 and rot.get(v)}
print(f"   {len(pontas)} pontas")

acc2no = {}
for v, a in pontas.items():
    acc2no.setdefault(a, v)
na_arvore = {a for a in reduzidos if a in acc2no}
fora = sorted(reduzidos - na_arvore)
print(f"   {len(na_arvore)} dos {len(reduzidos)} reduzidos estao na arvore")
if fora:
    print(f"   ausentes: {', '.join(fora)}")
if len(na_arvore) < 2:
    falha("menos de dois reduzidos na arvore; nada a testar")

# ---------- 3. enraiza numa ponta nao reduzida e desce ----------
raiz_ponta = next((v for v, a in pontas.items() if a not in reduzidos), None)
if raiz_ponta is None:
    falha("toda ponta e reduzida; nao ha onde enraizar")

filhos, pai = defaultdict(list), {raiz_ponta: None}
pilha = [raiz_ponta]
while pilha:
    u = pilha.pop()
    for w, _ in viz[u]:
        if w not in pai:
            pai[w] = u; filhos[u].append(w); pilha.append(w)

ordem = []
pilha = [raiz_ponta]
while pilha:
    u = pilha.pop(); ordem.append(u); pilha.extend(filhos[u])
ordem.reverse()                      # dos nos para a raiz

folhas_sob = {}
for u in ordem:
    if not filhos[u]:
        folhas_sob[u] = {pontas[u]} if u in pontas else set()
    else:
        s = set()
        for w in filhos[u]:
            s |= folhas_sob[w]
        folhas_sob[u] = s

# ---------- 4. monofilia e menor clado que os contem ----------
menor = None
for u in ordem:
    if na_arvore <= folhas_sob[u] and (menor is None or
                                       len(folhas_sob[u]) < len(folhas_sob[menor])):
        menor = u
print()
if menor is None:
    print("os reduzidos nao cabem em nenhum clado desta raiz (verifique a arvore)")
else:
    dentro = folhas_sob[menor]
    extras = sorted(dentro - na_arvore)
    sup = rot.get(menor, "")
    if not extras:
        print(f"MONOFILETICOS: os {len(na_arvore)} reduzidos formam um clado"
              + (f", suporte {sup}" if sup else ""))
    else:
        print(f"NAO monofileticos. O menor clado que os contem tem "
              f"{len(dentro)} pontas: os {len(na_arvore)} reduzidos mais "
              f"{len(extras)} nao reduzidos" + (f", suporte {sup}" if sup else ""))
        for a in extras[:12]:
            print(f"   dentro do clado, nao reduzido: {a:<18}{grupo.get(a, '?')}"
                  f"  {tam.get(a, float('nan')):.2f} Mb" if a in tam
                  else f"   dentro do clado, nao reduzido: {a}")
        if len(extras) > 12:
            print(f"   ...e mais {len(extras) - 12}")

# ---------- 5. parcimonia: quantos eventos ----------
# Fitch: a contagem acontece DENTRO da descida, a cada intersecao vazia.
# Conta-la depois, comparando pai e filho, nao funciona: um no ambiguo guarda
# {True, False} e nunca fica disjunto de nada, o que zera o resultado.
est, mudancas = {}, 0
for u in ordem:
    if not filhos[u]:
        a = pontas.get(u)
        est[u] = {True} if a in na_arvore else ({False} if a in grupo else {True, False})
    else:
        inter = None
        for w in filhos[u]:
            inter = est[w] if inter is None else inter & est[w]
        if inter:
            est[u] = inter
        else:
            uni = set()
            for w in filhos[u]:
                uni |= est[w]
            est[u] = uni
            mudancas += 1
print(f"\nparcimonia sobre o carater reduzido/nao reduzido: "
      f"{mudancas} mudanca(s) de estado minimas")
print("Esse e o numero de eventos independentes de reducao que os dados exigem.")
if mudancas <= 2:
    print("\nLEITURA: a reducao e um evento, nao catorze. Tratar os genomas reduzidos")
    print("como replicatas independentes e pseudorreplicacao, e a comparacao da")
    print("familia contra eles vale como comparacao contra UMA linhagem.")
else:
    print(f"\nLEITURA: a reducao ocorreu {mudancas} vezes de forma independente.")
    print("Nesse caso a comparacao nao e pseudorreplicada e a retencao da familia")
    print("se destaca contra eventos repetidos, nao contra um acidente unico.")
print("\n>>> SCRIPT FINISHED <<<")
