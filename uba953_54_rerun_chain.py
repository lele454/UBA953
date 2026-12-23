#!/usr/bin/env python3
"""Re-run the chain that depends on the biosynthetic annotation, after script 21
was corrected to take all quality-filtered outgroup genomes instead of the first
few per habitat.

Everything downstream reads completude_por_genoma.tsv by that exact name, so the
corrected table has to take that name before the chain runs. This script keeps
the old one as completude_por_genoma_pre77.tsv, installs the new one, runs the
four steps in order, and then says what actually changed in the ancestral
reconstruction, which is the number the manuscript quotes.

It does not touch scripts 29 and 34 (motility, competition), which feed Figure 4
and need their own hmmsearch over the new proteomes. Those are expensive and are
left to a separate run.

Usage:
    python3 scripts/uba953_54_rerun_chain.py              # check, then run
    python3 scripts/uba953_54_rerun_chain.py --so-checa   # check only
"""
import os, shutil, subprocess, sys
from collections import defaultdict

PROJ = os.path.expanduser("~/uba953")
BIO = f"{PROJ}/12_biossintese"
FIG = f"{PROJ}/20_figuras"
AQUI = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(AQUI)
SO_CHECA = "--so-checa" in sys.argv

CANON = f"{BIO}/completude_por_genoma.tsv"
NOVO = f"{BIO}/completude_por_genoma_v2.tsv"
RESERVA = f"{BIO}/completude_por_genoma_pre77.tsv"
ANC = f"{FIG}/ancestral_modulos.tsv"


def falha(m):
    sys.exit(f"\n[PARE] {m}\n")


# Os scripts irmaos nem sempre estao ao lado deste: a copia solta vive em
# ~/Downloads e o clone do repositorio separa scripts/ de figures/. Procura em
# todos os lugares plausiveis e diz onde procurou quando nao acha.
ONDE = [AQUI, os.path.join(REPO, "scripts"), os.path.join(REPO, "figures"),
        os.path.expanduser("~/Downloads"), f"{PROJ}/scripts", f"{PROJ}/figures"]


def acha_script(nome):
    for d in ONDE:
        c = os.path.join(d, nome)
        if os.path.exists(c):
            return c
    return None


def modulos_100(caminho):
    """Modules the file reconstructs as present in the MRCA at the 100% threshold."""
    if not os.path.exists(caminho):
        return None
    achados = set()
    with open(caminho) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        col_m = i.get("modulo"); col_l = i.get("limiar"); col_e = i.get("mrca_enxertada")
        if col_m is None or col_e is None:
            return None
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if col_l is not None and p[col_l].strip() not in ("100", "100.0", "1.0"):
                continue
            if p[col_e].strip().lower() in ("presente", "present", "1", "true"):
                achados.add(p[col_m])
    return achados


def conta_externos(caminho):
    grupos = defaultdict(set)
    with open(caminho) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            grupos[p[i["grupo"]]].add(p[i["accession"]])
    return grupos


# ---------------------------------------------------------------- 1. preflight
print("=== checagem ===")
if not os.path.isdir(PROJ) or not os.listdir(PROJ):
    falha(f"{PROJ} esta vazio ou ausente. O HD externo esta montado? "
          "~/uba953 e um link simbolico para ele.")
print(f"ok   {PROJ} montado")

if not os.path.exists(NOVO):
    falha(f"{NOVO} nao existe. Rode primeiro:\n"
          f"       python3 {AQUI}/uba953_21_biosynthesis.py --sufixo _v2")
g = conta_externos(NOVO)
ext = {k: v for k, v in g.items() if k.startswith("EXT")}
fam = sum(len(v) for k, v in g.items() if not k.startswith("EXT"))
n_ext = sum(len(v) for v in ext.values())
print(f"ok   {NOVO}")
print(f"     {fam} genomas da familia, {n_ext} externos")
for k in sorted(ext, key=lambda x: -len(ext[x])):
    print(f"       {k:<24}{len(ext[k]):>3}")
if n_ext < 40:
    falha(f"so {n_ext} externos nesse arquivo; esperava ~77. "
          "Parece ser a versao antiga, nao a corrigida.")

antes = modulos_100(ANC)
if antes is None:
    print(f"aviso  {ANC} ausente ou sem as colunas esperadas; "
          "nao vai dar para comparar antes/depois")
else:
    print(f"ok   reconstrucao atual: {len(antes)} modulos a 100%")

PRECISA = ["ancestral.py", "maintenance.py", "table3.py", "supplement.py"]
caminhos, faltando = {}, []
for n in PRECISA:
    c = acha_script(n)
    if c:
        caminhos[n] = c
    else:
        faltando.append(n)
if faltando:
    falha("nao encontrei: " + ", ".join(faltando) + "\n"
          "       Procurei em:\n" + "".join(f"         {d}\n" for d in ONDE) +
          "       Ponha esses arquivos junto deste script, ou rode este a partir\n"
          "       da pasta scripts/ do repositorio clonado.")
print("ok   os quatro scripts da cadeia foram localizados")
for n in PRECISA:
    print(f"       {n:<18}{caminhos[n]}")

if SO_CHECA:
    print("\n--so-checa: nada foi alterado.")
    sys.exit(0)

# ------------------------------------------------------- 2. install the new table
print("\n=== instalando a tabela corrigida ===")
if os.path.exists(CANON) and not os.path.exists(RESERVA):
    shutil.copy2(CANON, RESERVA)
    print(f"ok   antiga guardada em {RESERVA}")
elif os.path.exists(RESERVA):
    print(f"ok   {RESERVA} ja existe; mantida")
shutil.copy2(NOVO, CANON)
print(f"ok   {NOVO} -> {CANON}")

# ---------------------------------------------------------------- 3. the chain
etapas = [
    ("reconstrucao ancestral", [sys.executable, caminhos["ancestral.py"]]),
    ("decaimento / manutencao", [sys.executable, caminhos["maintenance.py"]]),
    ("Tabela 3", [sys.executable, caminhos["table3.py"], CANON]),
    ("suplementar", [sys.executable, caminhos["supplement.py"]]),
]
for rot, cmd in etapas:
    print(f"\n=== {rot} ===")
    r = subprocess.run(cmd, cwd=FIG)
    if r.returncode != 0:
        # So oferece o desfazer se a reserva existe de fato: quando nao havia
        # tabela canonica antes, nao ha nada para restaurar, e mandar copiar um
        # arquivo inexistente num momento desses e pior que nao dizer nada.
        desfaz = (f"\n       Para desfazer: cp {RESERVA} {CANON}"
                  if os.path.exists(RESERVA) else
                  f"\n       Nao havia {os.path.basename(CANON)} antes, entao nao ha "
                  f"o que restaurar; apague-o se quiser voltar ao estado anterior.")
        falha(f"'{rot}' terminou com codigo {r.returncode}. "
              f"A cadeia parou aqui; as etapas seguintes nao rodaram." + desfaz)
    print(f"ok   {rot}")

# ----------------------------------------------------------------- 4. what moved
print("\n" + "=" * 60)
depois = modulos_100(ANC)
if antes is None or depois is None:
    print("nao foi possivel comparar antes/depois da reconstrucao ancestral.")
else:
    print(f"MODULOS ANCESTRAIS A 100%:  {len(antes)} antes  ->  {len(depois)} depois")
    saiu, entrou = sorted(antes - depois), sorted(depois - antes)
    if not saiu and not entrou:
        print("  nenhuma mudanca: o numero que o manuscrito cita continua valido.")
    else:
        for m in saiu:
            print(f"  SAIU    {m}")
        for m in entrou:
            print(f"  ENTROU  {m}")
        print("\n  O manuscrito cita esse numero por extenso e lista os modulos:")
        print("  procure 'doze modulos sao reconstruidos no MRCA' e corrija a lista.")
print("\nFalta ainda, para a Figura 4: scripts 29 e 34 refeitos sobre os novos")
print("proteomas externos (hmmsearch, caro). A linha 'Opitutales outgroup' da")
print("figura usa 14 genomas, nao 77, e mistura o clado reduzido com os demais.")
print("\n>>> SCRIPT FINISHED <<<")
