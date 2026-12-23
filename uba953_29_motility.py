#!/usr/bin/env python3
"""Motility, chemotaxis, pili and stress response, per clade."""
import glob, gzip, os, re, subprocess, sys, time, urllib.request
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
MOT = f"{TRAB}/motilidade"
KOFAM = "/home/mestre-leandro/db/kofam"
PFAM = "/home/mestre-leandro/db/pfam/Pfam-A.hmm"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA = f"{PROJ}/16_motilidade"
FAA = f"{TRAB}/bio/proteomas.faa"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(MOT, exist_ok=True); os.makedirs(SAIDA, exist_ok=True)

if not os.path.exists(FAA):
    sys.exit(f"could not find {FAA} (run script 21 first)")

VIAS = {"map02040": "flagelo", "map02030": "quimiotaxia"}
DOMS = {
    "MCPsignal": "quimiotaxia (MCP)",
    "CheW": "quimiotaxia (CheW)",
    "Flagellin_N": "flagelo (flagelina)",
    "N_methyl": "pili tipo IV (pilina)",
    "PilZ": "pili tipo IV (PilZ)",
    "HisKA": "dois componentes (quinase)",
    "Response_reg": "dois componentes (regulador)",
    "Catalase": "estresse oxidativo (catalase)",
    "AhpC-TSA": "estresse oxidativo (peroxirredoxina)",
    "Sod_Fe_N": "estresse oxidativo (SOD Fe/Mn)",
    "Sod_Cu": "estresse oxidativo (SOD Cu/Zn)",
    "Peroxidase": "estresse oxidativo (peroxidase)",
}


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


# ---------- 1. KOs of the pathways ----------
cache = f"{SAIDA}/kos_vias.tsv"
via_kos = defaultdict(set)
if os.path.exists(cache):
    for ln in open(cache):
        p = ln.rstrip("\n").split("\t")
        if len(p) == 2:
            via_kos[p[0]].add(p[1])
else:
    for mid, nome in VIAS.items():
        txt = pega(f"https://rest.kegg.jp/link/ko/{mid}")
        for ln in txt.splitlines():
            m = re.search(r"ko:(K\d{5})", ln)
            if m:
                via_kos[nome].add(m.group(1))
        print(f"  {nome}: {len(via_kos[nome])} KOs")
        time.sleep(0.34)
    with open(cache, "w") as out:
        for v, ks in via_kos.items():
            for k in sorted(ks):
                out.write(f"{v}\t{k}\n")
for v, ks in via_kos.items():
    print(f"{v}: {len(ks)} KOs")
if not via_kos:
    sys.exit("could not obtain the KOs from KEGG")

alvo_kos = set().union(*via_kos.values())

# ---------- 2. perfis reduzidos ----------
pdir = f"{KOFAM}/profiles"
if not os.path.isdir(pdir):
    g = [x for x in glob.glob(f"{KOFAM}/*/profiles") if os.path.isdir(x)]
    pdir = g[0] if g else sys.exit("profiles/ not found")
hmm_ko = f"{MOT}/kos.hmm"
if not os.path.exists(hmm_ko):
    n = 0
    with open(hmm_ko, "w") as out:
        for ko in sorted(alvo_kos):
            c = f"{pdir}/{ko}.hmm"
            if os.path.exists(c):
                out.write(open(c).read()); n += 1
    print(f"{n} perfis KOfam concatenados")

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

# ---------- 3. Pfam domains ----------
hmm_pf = f"{MOT}/doms.hmm"
if not os.path.exists(hmm_pf):
    chaves = f"{MOT}/chaves.txt"
    open(chaves, "w").write("\n".join(DOMS) + "\n")
    r = subprocess.run([f"{ENV}/hmmfetch", "-o", hmm_pf, "-f", PFAM, chaves],
                       env=amb, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(hmm_pf):
        print(f"  hmmfetch falhou: {(r.stderr or '').strip()[:200]}")
        hmm_pf = None
    else:
        achou = {l.split()[1] for l in open(hmm_pf) if l.startswith("NAME")}
        print(f"{len(achou)} Pfam domains extracted; missing: "
              f"{sorted(set(DOMS) - achou) or 'none'}")

# ---------- 4. buscas ----------
def busca(hmm, rot, extra):
    tbl = f"{MOT}/{rot}.tbl"
    if os.path.exists(tbl) and os.path.getsize(tbl) > 500:
        return tbl
    print(f"  hmmsearch {rot}...", flush=True)
    r = subprocess.run([f"{ENV}/hmmsearch", "--tblout", tbl, "--cpu", "8"]
                       + extra + [hmm, FAA], env=amb, stdout=subprocess.DEVNULL)
    return tbl if r.returncode == 0 else None


print("\n=== BUSCAS ===")
t_ko = busca(hmm_ko, "kos", ["-E", "1e-5"])
t_pf = busca(hmm_pf, "doms", ["--cut_ga"]) if hmm_pf else None

ko_por_genoma = defaultdict(lambda: defaultdict(int))
if t_ko:
    for ln in open(t_ko):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 6:
            continue
        ko = c[2] if re.match(r"K\d{5}", c[2]) else (
            c[3] if len(c) > 3 and re.match(r"K\d{5}", c[3]) else None)
        if not ko:
            continue
        try:
            score = float(c[5])
        except ValueError:
            continue
        t = lim.get(ko)
        if t is not None and score < t:
            continue
        ko_por_genoma[c[0].split("|")[0]][ko] += 1

pf_por_genoma = defaultdict(lambda: defaultdict(int))
if t_pf:
    for ln in open(t_pf):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 4:
            continue
        pf_por_genoma[c[0].split("|")[0]][c[2]] += 1

# ---------- 5. clades ----------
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

genomas = set(ko_por_genoma) | set(pf_por_genoma)
grupos = defaultdict(list)
for a in genomas:
    grupos[clado.get(a) or hab.get(a, "?")].append(a)
ORD = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
ordem = [g for g in ORD if g in grupos] + sorted(g for g in grupos if g not in ORD)

print("\n=== DISTINCT SYSTEM GENES (mean per genome / total in the pathway) ===")
cols = sorted(via_kos)
print(f"{'grupo':<20}{'n':>4}" + "".join(f"{c[:18]:>22}" for c in cols))
for g in ordem:
    gs = grupos[g]
    linha = []
    for c in cols:
        v = sum(len(set(ko_por_genoma[a]) & via_kos[c]) for a in gs) / len(gs)
        linha.append(f"{v:.1f} / {len(via_kos[c])}")
    print(f"{g:<20}{len(gs):>4}" + "".join(f"{x:>22}" for x in linha))

if t_pf:
    print("\n=== Pfam DOMAINS (mean copies per genome) ===")
    dcols = [d for d in DOMS if any(d in pf_por_genoma[a] for a in genomas)]
    print(f"{'grupo':<20}" + "".join(f"{d[:11]:>13}" for d in dcols))
    for g in ordem:
        gs = grupos[g]
        print(f"{g:<20}" + "".join(
            f"{sum(pf_por_genoma[a].get(d, 0) for a in gs)/len(gs):>13.1f}"
            for d in dcols))

with open(f"{SAIDA}/motilidade_por_genoma.tsv", "w") as out:
    out.write("accession\tgrupo\tcategoria\tchave\tn\n")
    for g in ordem:
        for a in grupos[g]:
            for c in cols:
                for ko in sorted(set(ko_por_genoma[a]) & via_kos[c]):
                    out.write(f"{a}\t{g}\t{c}\t{ko}\t{ko_por_genoma[a][ko]}\n")
            for d, n in sorted(pf_por_genoma[a].items()):
                out.write(f"{a}\t{g}\tpfam\t{d}\t{n}\n")
print(f"\ntabela: {SAIDA}/motilidade_por_genoma.tsv")
print("\n>>> SCRIPT FINISHED <<<")
