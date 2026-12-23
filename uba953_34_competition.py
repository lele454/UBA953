#!/usr/bin/env python3
"""Secretion and defence per clade: T6SS, T4SS, restriction-modification, CRISPR, TA."""
import glob, gzip, os, re, subprocess, sys, time, urllib.request
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
COMP = f"{TRAB}/competicao"
KOFAM = "/home/mestre-leandro/db/kofam"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA = f"{PROJ}/18_competicao"
FAA = f"{TRAB}/bio/proteomas.faa"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(COMP, exist_ok=True); os.makedirs(SAIDA, exist_ok=True)
if not os.path.exists(FAA):
    sys.exit(f"could not find {FAA}")

VIAS = ["map03070", "map02048"]
CLASSES = [
    ("T6SS",        ("type vi", "t6ss", "impa", "vgrg", "hcp", "vipa", "vipb",
                     "tssa", "tssb", "tssc", "tssf", "tssg", "tssj", "tssk",
                     "tssl", "tssm", "clpv")),
    ("T4SS",        ("type iv secretion", "virb", "vird4", "t4ss", "trb")),
    ("T3SS",        ("type iii secretion", "t3ss", "sct", "hrc")),
    ("T2SS",        ("type ii secretion", "gsp", "t2ss")),
    ("T1SS",        ("type i secretion", "tolc", "hlyb", "hlyd")),
    ("T5SS/CDI",    ("autotransporter", "two-partner", "cdia", "cdib", "hemolysin activat")),
    ("Sec/Tat",     ("sec-", "secy", "sece", "secg", "seca", "secb", "secd", "secf",
                     "yajc", "yidc", "tata", "tatb", "tatc", "ffh", "ftsy")),
    ("restricao",   ("restriction", "methyltransferase", "hsds", "hsdm", "hsdr",
                     "modificacao", "mcra", "mrr")),
    ("CRISPR",      ("cas", "crispr", "cmr", "csm", "csy", "cse", "csn")),
    ("toxina-anti", ("toxin-antitoxin", "antitoxin", "addiction", "rela", "mazf",
                     "mazE", "higa", "higb", "vapb", "vapc", "parde", "hipa")),
    ("abortiva",    ("abortive infection", "abi")),
]


def pega(url, tent=3):
    for k in range(tent):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if k == tent - 1:
                print(f"    falhou: {str(e)[:120]}")
            time.sleep(2)
    return ""


cache = f"{SAIDA}/kos_classes.tsv"
classe_kos = defaultdict(set)
if os.path.exists(cache):
    for ln in open(cache):
        p = ln.rstrip("\n").split("\t")
        if len(p) == 2:
            classe_kos[p[0]].add(p[1])
else:
    nomes = {}
    print("downloading the KO names...", flush=True)
    for ln in pega("https://rest.kegg.jp/list/ko").splitlines():
        p = ln.split("\t")
        if len(p) == 2:
            nomes[p[0].replace("ko:", "")] = p[1].lower()
    print(f"  {len(nomes)} KOs")
    alvo = set()
    for v in VIAS:
        txt = pega(f"https://rest.kegg.jp/link/ko/{v}")
        ks = {m.group(1) for m in (re.search(r"ko:(K\d{5})", l)
                                   for l in txt.splitlines()) if m}
        print(f"  {v}: {len(ks)} KOs")
        alvo |= ks
        time.sleep(0.34)
    for ko in alvo:
        nm = nomes.get(ko, "")
        for cl, chaves in CLASSES:
            if any(c in nm for c in chaves):
                classe_kos[cl].add(ko); break
        else:
            classe_kos["outros"].add(ko)
    with open(cache, "w") as out:
        for cl, ks in classe_kos.items():
            for k in sorted(ks):
                out.write(f"{cl}\t{k}\n")
for cl in [c for c, _ in CLASSES] + ["outros"]:
    if classe_kos.get(cl):
        print(f"  {cl:<14}{len(classe_kos[cl]):>4} KOs")
alvo_kos = set().union(*classe_kos.values())
if not alvo_kos:
    sys.exit("could not build the KO classes")

pdir = f"{KOFAM}/profiles"
if not os.path.isdir(pdir):
    g = [x for x in glob.glob(f"{KOFAM}/*/profiles") if os.path.isdir(x)]
    pdir = g[0] if g else sys.exit("profiles/ not found")
hmm = f"{COMP}/kos.hmm"
if not os.path.exists(hmm):
    n = 0
    with open(hmm, "w") as out:
        for ko in sorted(alvo_kos):
            c = f"{pdir}/{ko}.hmm"
            if os.path.exists(c):
                out.write(open(c).read()); n += 1
    print(f"{n} perfis concatenados")

lim = {}
kl = f"{KOFAM}/ko_list"
if not os.path.exists(kl):
    g = glob.glob(f"{KOFAM}/*/ko_list"); kl = g[0] if g else None
if kl:
    for ln in open(kl):
        p = ln.rstrip("\n").split("\t")
        if len(p) < 3 or p[0] == "knum":
            continue
        try:
            lim[p[0]] = float(p[1])
        except ValueError:
            lim[p[0]] = None

tbl = f"{COMP}/kos.tbl"
if not (os.path.exists(tbl) and os.path.getsize(tbl) > 500):
    print("\nrodando hmmsearch...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch", "--tblout", tbl, "--cpu", "8",
                    "-E", "1e-5", hmm, FAA], env=amb, check=True,
                   stdout=subprocess.DEVNULL)

porgen = defaultdict(set)
for ln in open(tbl):
    if ln.startswith("#"):
        continue
    c = ln.split()
    if len(c) < 6:
        continue
    ko = c[2] if re.match(r"K\d{5}", c[2]) else None
    if not ko:
        continue
    try:
        score = float(c[5])
    except ValueError:
        continue
    t = lim.get(ko)
    if t is not None and score < t:
        continue
    porgen[c[0].split("|")[0]].add(ko)

clado = {}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz", "rt",
               encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        clado[a] = dict(y.split("__", 1)
                        for y in p[i["gtdb_taxonomy"]].split(";")).get("g", "?")
hab = {}
ch = f"{PROJ}/09_ancestral/habitat_externos.tsv"
if os.path.exists(ch):
    for ln in open(ch):
        if ln.startswith("accession"):
            continue
        p = ln.rstrip("\n").split("\t")
        hab[p[0]] = f"EXT:{p[2]}"

grupos = defaultdict(list)
for a in porgen:
    grupos[clado.get(a) or hab.get(a, "?")].append(a)
ORD = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
ordem = [g for g in ORD if g in grupos] + sorted(g for g in grupos if g not in ORD)
cols = [c for c, _ in CLASSES if classe_kos.get(c)]

print("\n=== DISTINCT GENES PER SYSTEM (mean per genome) ===")
print(f"{'grupo':<20}{'n':>4}" + "".join(f"{c[:11]:>13}" for c in cols))
for g in ordem:
    gs = grupos[g]
    print(f"{g:<20}{len(gs):>4}" + "".join(
        f"{sum(len(porgen[a] & classe_kos[c]) for a in gs)/len(gs):>13.1f}"
        for c in cols))

with open(f"{SAIDA}/competicao_por_genoma.tsv", "w") as out:
    out.write("accession\tgrupo\tsistema\tKO\n")
    for g in ordem:
        for a in grupos[g]:
            for c in cols:
                for ko in sorted(porgen[a] & classe_kos[c]):
                    out.write(f"{a}\t{g}\t{c}\t{ko}\n")
print(f"\ntabela: {SAIDA}/competicao_por_genoma.tsv")
print("\n>>> SCRIPT FINISHED <<<")
