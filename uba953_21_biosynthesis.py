#!/usr/bin/env python3
"""Completeness of biosynthetic pathways (amino acid and vitamin) per clade.

The outgroup selection used to take the first N genomes per habitat in file
order, with no quality filter, while the ingroup was filtered at completeness
>= 90% and contamination <= 5%. That asymmetry put six unusable genomes among
the fourteen externals -- two of them recovering no complete module at all --
and made the family-versus-order comparison impossible. The outgroup now goes
through the same filter as the ingroup, every genome that passes is kept, and
the rejected ones are listed with the reason.

Usage:  python3 scripts/uba953_21_biosynthesis.py [bac120_metadata.tsv.gz]
        python3 scripts/uba953_21_biosynthesis.py --sufixo _v2   (keeps the old outputs)
"""
import glob, gzip, os, re, subprocess, sys, time, urllib.request
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
TRAB = "/var/tmp/uba953_anot"
KOFAM = "/home/mestre-leandro/db/kofam"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA = f"{PROJ}/12_biossintese"
POR_CLADO = 6
MIN_COMPL, MAX_CONT = 90.0, 5.0   # o mesmo filtro aplicado ao grupo interno
POR_HABITAT = None                # teto por habitat; None = todos os que passam
SUF = ""
if "--sufixo" in sys.argv:
    SUF = sys.argv[sys.argv.index("--sufixo") + 1]
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(SAIDA, exist_ok=True)
os.makedirs(f"{TRAB}/bio", exist_ok=True)

AA = ("alanine arginine asparagine aspartate cysteine glutamate glutamine glycine "
      "histidine isoleucine leucine lysine methionine phenylalanine proline serine "
      "threonine tryptophan tyrosine valine ornithine shikimate").split()
VIT = ("thiamine riboflavin pantothenate coenzyme pyridoxal biotin folate "
       "tetrahydrofolate cobalamin nad menaquinone ubiquinone heme siroheme "
       "lipoic molybdenum").split()


def pega(url, tent=3):
    for k in range(tent):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            print(f"    tentativa {k+1} falhou: {e}")
            time.sleep(2)
    return ""


# ---------- 1. modules ----------
cache_mod = f"{SAIDA}/modulos.tsv"
mods = {}
if os.path.exists(cache_mod):
    for ln in open(cache_mod):
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 4:
            mods[p[0]] = {"nome": p[1], "cat": p[2], "defi": p[3]}
    print(f"{len(mods)} modules from the cache")
else:
    print("downloading the KEGG module list...")
    lista = pega("https://rest.kegg.jp/list/module")
    alvo = {}
    for ln in lista.splitlines():
        p = ln.split("\t")
        if len(p) < 2:
            continue
        mid = p[0].replace("md:", "")
        nome = p[1].lower()
        if "biosynthesis" not in nome:
            continue
        if any(k in nome for k in AA):
            alvo[mid] = (p[1], "aminoacido")
        elif any(k in nome for k in VIT):
            alvo[mid] = (p[1], "vitamina")
    print(f"  {len(alvo)} biosynthetic modules selected")
    ids = list(alvo)
    for k in range(0, len(ids), 10):
        txt = pega("https://rest.kegg.jp/get/" + "+".join(ids[k:k+10]))
        atual, defi = None, []
        for ln in txt.splitlines():
            if ln.startswith("ENTRY"):
                atual = ln.split()[1]
            elif ln.startswith("DEFINITION"):
                defi = [ln[12:].strip()]
            elif defi and ln.startswith(" ") and not ln.startswith("  "):
                pass
            elif ln.startswith("///") and atual and defi:
                mods[atual] = {"nome": alvo[atual][0], "cat": alvo[atual][1],
                               "defi": " ".join(defi)}
                atual, defi = None, []
        time.sleep(0.34)
    with open(cache_mod, "w") as out:
        for m, d in sorted(mods.items()):
            out.write(f"{m}\t{d['nome']}\t{d['cat']}\t{d['defi']}\n")
    print(f"  definitions of {len(mods)} modules saved")

if not mods:
    sys.exit("could not obtain the KEGG modules")


def passos(defi):
    """splits the definition into top-level steps, respecting parentheses"""
    fora, prof, buf = [], 0, []
    for ch in defi:
        if ch == "(":
            prof += 1
        elif ch == ")":
            prof -= 1
        if ch == " " and prof == 0:
            if buf:
                fora.append("".join(buf)); buf = []
        else:
            buf.append(ch)
    if buf:
        fora.append("".join(buf))
    return [p for p in fora if "K" in p]


kos_alvo = set()
for d in mods.values():
    kos_alvo |= set(re.findall(r"K\d{5}", d["defi"]))
print(f"{len(kos_alvo)} KOs in the selected modules")

# ---------- 2. perfis reduzidos + limiares ----------
hmm_red = f"{TRAB}/bio/kofam_sel.hmm"
lim = {}
ko_list = f"{KOFAM}/ko_list"
if not os.path.exists(ko_list):
    g = glob.glob(f"{KOFAM}/*/ko_list")
    ko_list = g[0] if g else None
if ko_list:
    for ln in open(ko_list):
        p = ln.rstrip("\n").split("\t")
        if len(p) < 3 or p[0] == "knum":
            continue
        try:
            lim[p[0]] = (float(p[1]), p[2])
        except ValueError:
            lim[p[0]] = (None, p[2])
print(f"{len(lim)} thresholds read from {ko_list}")

if not os.path.exists(hmm_red):
    pdir = f"{KOFAM}/profiles"
    if not os.path.isdir(pdir):
        g = [x for x in glob.glob(f"{KOFAM}/*/profiles") if os.path.isdir(x)]
        pdir = g[0] if g else None
    if not pdir:
        sys.exit(f"could not find profiles/ at {KOFAM}")
    n = 0
    with open(hmm_red, "w") as out:
        for ko in sorted(kos_alvo):
            cam = f"{pdir}/{ko}.hmm"
            if os.path.exists(cam):
                out.write(open(cam).read()); n += 1
    print(f"{n} perfis concatenados em {hmm_red}")

# ---------- 3. genomes ----------
cache_h = f"{PROJ}/09_ancestral/habitat_externos.tsv"
ext_todos = {}
if os.path.exists(cache_h):
    for ln in open(cache_h):
        if ln.startswith("accession"):
            continue
        q = ln.rstrip("\n").split("\t")
        if len(q) >= 3:
            ext_todos[q[0]] = (q[1], q[2])
print(f"{len(ext_todos)} outgroup genomes with a habitat on record")

def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

cand, qual_ext = [], {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    iC = i.get("checkm2_completeness", i.get("checkm_completeness"))
    iX = i.get("checkm2_contamination", i.get("checkm_contamination"))
    iN = i.get("n50_contigs", i.get("n50_scaffolds"))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        acc_n = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        if acc_n in ext_todos:
            qual_ext[acc_n] = (f(p[iC]), f(p[iX]), f(p[iN]))
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        c, x = f(p[iC]), f(p[iX])
        if not c or c < 90 or (x or 0) > 5:
            continue
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        g = dict(y.split("__", 1) for y in p[i["gtdb_taxonomy"]].split(";")).get("g", "?")
        cand.append((g, c, f(p[iN]) or 0, acc))

escolha = {}
for g in sorted({c[0] for c in cand}):
    sub = sorted([c for c in cand if c[0] == g], key=lambda t: (-t[1], -t[2]))
    for _, _, _, a in sub[:POR_CLADO]:
        if os.path.exists(f"{TRAB}/faa/{a}.faa"):
            escolha[a] = g
print(f"\n{len(escolha)} ingroup genomes selected")

ext, recusados = {}, []
for a in sorted(ext_todos):
    fam, hab = ext_todos[a]
    if not os.path.exists(f"{TRAB}/ext_faa/{a}.faa"):
        recusados.append((a, hab, "no proteome in ext_faa/")); continue
    q = qual_ext.get(a)
    if q is None:
        recusados.append((a, hab, "no GTDB metadata")); continue
    c, x, n50 = q
    if c is None or c < MIN_COMPL or (x or 0) > MAX_CONT:
        recusados.append((a, hab, f"completeness {c}, contamination {x}")); continue
    ext[a] = (f"EXT:{hab}", c, n50 or 0.0)

if POR_HABITAT:
    porhab = defaultdict(list)
    for a, (g, c, n) in ext.items():
        porhab[g].append((-c, -n, a))
    ext = {a: ext[a] for g, L in porhab.items() for _, _, a in sorted(L)[:POR_HABITAT]}

ext = {a: v[0] for a, v in ext.items()}
print(f"{len(ext)} outgroup genomes selected "
      f"(completeness >= {MIN_COMPL}%, contamination <= {MAX_CONT}%)")
porg = defaultdict(int)
for g in ext.values():
    porg[g] += 1
for g in sorted(porg):
    print(f"   {g:<24}{porg[g]:>3}")
if recusados:
    print(f"\n{len(recusados)} outgroup genomes rejected:")
    for a, hab, por in recusados:
        print(f"   {a:<18}{hab:<16}{por}")

combinado = f"{TRAB}/bio/proteomas{SUF}.faa"
if not os.path.exists(combinado):
    with open(combinado, "w") as out:
        for a in list(escolha) + list(ext):
            src = (f"{TRAB}/faa/{a}.faa" if a in escolha
                   else f"{TRAB}/ext_faa/{a}.faa")
            for ln in open(src):
                out.write(f">{a}|{ln[1:].split()[0]}\n" if ln.startswith(">")
                          else ln.replace("*", ""))
n_seq = sum(1 for l in open(combinado) if l.startswith(">"))
print(f"{n_seq} proteins in the set\n")

# ---------- 4. hmmsearch ----------
tbl = f"{TRAB}/bio/kofam{SUF}.tbl"
if not (os.path.exists(tbl) and os.path.getsize(tbl) > 500):
    print("running hmmsearch (may take 30 to 60 min)...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch", "--tblout", tbl, "--cpu", "8",
                    "-E", "1e-5", hmm_red, combinado],
                   env=amb, check=True, stdout=subprocess.DEVNULL)

presente = defaultdict(set)
for ln in open(tbl):
    if ln.startswith("#"):
        continue
    c = ln.split()
    if len(c) < 6:
        continue
    seq, ko = c[0], c[2]
    m = re.match(r"K\d{5}", ko) or re.match(r"K\d{5}", c[3] if len(c) > 3 else "")
    ko = m.group(0) if m else None
    if not ko:
        continue
    try:
        score, ev = float(c[5]), float(c[4])
    except ValueError:
        continue
    t, tipo = lim.get(ko, (None, "full"))
    if t is not None and score < t:
        continue
    presente[seq.split("|")[0]].add(ko)

print(f"KOs detectados em {len(presente)} genomes\n")

# ---------- 5. completude ----------
def completude(kos, defi):
    ps = passos(defi)
    if not ps:
        return None
    ok = 0
    for p in ps:
        req = [k for k in re.findall(r"-?K\d{5}", p) if not k.startswith("-")]
        if any(k in kos for k in req):
            ok += 1
    return 100.0 * ok / len(ps)


grupos = {}
for a, g in list(escolha.items()) + list(ext.items()):
    grupos.setdefault(g, []).append(a)

ORD = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953",
       "EXT:hospedeiro", "EXT:agua marinha", "EXT:agua doce",
       "EXT:sedimento", "EXT:solo"]
ordem = [g for g in ORD if g in grupos] + [g for g in grupos if g not in ORD]

for cat in ("aminoacido", "vitamina"):
    ms = sorted([m for m, d in mods.items() if d["cat"] == cat])
    print(f"=== MEAN COMPLETENESS, {cat.upper()} ({len(ms)} modules) ===")
    print(f"{'grupo':<20}{'n':>4}{'mean %':>10}{'completos (100%)':>19}"
          f"{'ausentes (<25%)':>18}")
    for g in ordem:
        vals, cheios, vazios = [], 0, 0
        for a in grupos[g]:
            k = presente.get(a, set())
            cs = [completude(k, mods[m]["defi"]) for m in ms]
            cs = [c for c in cs if c is not None]
            if not cs:
                continue
            vals.append(sum(cs)/len(cs))
            cheios += sum(1 for c in cs if c >= 99.9)
            vazios += sum(1 for c in cs if c < 25)
        if not vals:
            continue
        n = len(vals)
        print(f"{g:<20}{n:>4}{sum(vals)/n:>10.1f}{cheios/n:>19.1f}{vazios/n:>18.1f}")
    print()

# ---------- recuperacao por genoma: expoe anotacao falha ----------
# Seis dos catorze externos da primeira rodada recuperavam menos de dez modulos
# dos 130, dois deles nenhum, e isso passou despercebido porque so as medias por
# grupo eram impressas. Aqui cada genoma aparece, e os suspeitos sao marcados.
MIN_MOD = 8
print("=== recuperacao de modulo por genoma ===")
print(f"{'accession':<18}{'grupo':<24}{'100%':>6}{'80%':>6}")
suspeitos = []
for g in ordem:
    for a in sorted(grupos[g]):
        k = presente.get(a, set())
        cs = [completude(k, d["defi"]) for d in mods.values()]
        cs = [c for c in cs if c is not None]
        n100 = sum(1 for c in cs if c >= 99.9)
        n080 = sum(1 for c in cs if c >= 80)
        marca = "  <<< suspeito" if n100 < MIN_MOD else ""
        print(f"{a:<18}{g:<24}{n100:>6}{n080:>6}{marca}")
        if n100 < MIN_MOD:
            suspeitos.append((a, g, n100))
if suspeitos:
    print(f"\n{len(suspeitos)} genomas com menos de {MIN_MOD} modulos completos.")
    print("Anotacao provavelmente falhou; nao use estes genomas em comparacao de")
    print("retencao, e declare a exclusao no texto:")
    for a, g, n in suspeitos:
        print(f"   {a:<18}{g:<24}{n} modulos")
else:
    print(f"\nnenhum genoma abaixo de {MIN_MOD} modulos completos.")
print()

with open(f"{SAIDA}/completude_por_genoma{SUF}.tsv", "w") as out:
    out.write("accession\tgrupo\tmodulo\tnome\tcategoria\tcompletude\n")
    for g in ordem:
        for a in grupos[g]:
            k = presente.get(a, set())
            for m, d in sorted(mods.items()):
                c = completude(k, d["defi"])
                if c is not None:
                    out.write(f"{a}\t{g}\t{m}\t{d['nome']}\t{d['cat']}\t{c:.1f}\n")
print(f"table: {SAIDA}/completude_por_genoma{SUF}.tsv")
print("\n>>> SCRIPT FINISHED <<<")
