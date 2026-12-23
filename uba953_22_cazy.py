#!/usr/bin/env python3
"""CAZy profile per clade, whole proteomes."""
import glob, gzip, os, re, subprocess, sys
from collections import defaultdict, Counter

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA = f"{PROJ}/13_cazy"
FAA = f"{TRAB}/bio/proteomas.faa"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(SAIDA, exist_ok=True)

if not os.path.exists(FAA):
    sys.exit(f"could not find {FAA} (run script 21 first)")

cazy = None
for p in (f"/home/mestre-leandro/db/dbcan/dbCAN*.txt",
          f"/home/mestre-leandro/db/dbcan/dbCAN*.hmm",
          f"/home/mestre-leandro/db/dbcan/*.hmm"):
    g = sorted(glob.glob(p))
    if g:
        cazy = g[0]; break
if not cazy:
    sys.exit("could not find the dbCAN HMM")
print(f"dbCAN: {cazy}")

tbl = f"{TRAB}/bio/cazy_proteomas.domtbl"
if not (os.path.exists(tbl) and os.path.getsize(tbl) > 500):
    print("running hmmsearch dbCAN (20 to 40 min)...", flush=True)
    r = subprocess.run([f"{ENV}/hmmsearch", "--domtblout", tbl, "--cpu", "8",
                        "-E", "1e-15", cazy, FAA], env=amb,
                       stdout=subprocess.DEVNULL)
    if r.returncode != 0:
        sys.exit(f"hmmsearch falhou (codigo {r.returncode})")

# best hit per protein, with a minimum profile coverage
melhor = {}
for ln in open(tbl):
    if ln.startswith("#"):
        continue
    c = ln.split()
    if len(c) < 23:
        continue
    seq, fam, ev = c[0], c[3], float(c[6])
    try:
        qlen, hf, ht = int(c[5]), int(c[15]), int(c[16])
    except ValueError:
        continue
    if qlen and (ht - hf) / qlen < 0.35:
        continue
    if seq not in melhor or ev < melhor[seq][1]:
        melhor[seq] = (re.sub(r"\.hmm$", "", fam), ev)

por_genoma = defaultdict(Counter)
for seq, (fam, _) in melhor.items():
    por_genoma[seq.split("|")[0]][fam] += 1
print(f"{len(melhor)} proteins with CAZy in {len(por_genoma)} genomes\n")

# clades
clado = {}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz", "rt",
               encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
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
for a in por_genoma:
    grupos[clado.get(a) or hab.get(a, "?")].append(a)

ORD = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
ordem = [g for g in ORD if g in grupos] + sorted(g for g in grupos if g not in ORD)

print("=== TOTAL CAZy PER GENOME ===")
print(f"{'grupo':<20}{'n':>4}{'CAZy/genoma':>14}{'distinct families':>20}")
for g in ordem:
    gs = grupos[g]
    tot = sum(sum(por_genoma[a].values()) for a in gs) / len(gs)
    fam = sum(len(por_genoma[a]) for a in gs) / len(gs)
    print(f"{g:<20}{len(gs):>4}{tot:>14.1f}{fam:>20.1f}")

CLASSES = {
    "celulase":      ["GH5", "GH6", "GH8", "GH9", "GH12", "GH44", "GH45", "GH48",
                      "GH51", "GH74", "GH94"],
    "hemicelulase":  ["GH10", "GH11", "GH26", "GH30", "GH43", "GH53", "GH67",
                      "GH115", "GH120", "CE1", "CE2", "CE3", "CE4", "CE6", "CE7"],
    "pectina":       ["GH28", "PL1", "PL2", "PL3", "PL4", "PL9", "PL11", "CE8",
                      "CE12"],
    "amido/glicog.": ["GH13", "GH14", "GH15", "GH57", "GH77", "GH97", "GH119"],
    "glicano hosp.": ["GH20", "GH29", "GH33", "GH84", "GH85", "GH89", "GH95",
                      "GH101", "GH110", "GH112", "GH123", "GH129", "GH2", "GH16"],
    "quitina":       ["GH18", "GH19", "CE14", "AA15"],
    "oxidativas":    ["AA1", "AA2", "AA3", "AA4", "AA5", "AA6", "AA7", "AA9",
                      "AA10", "AA11", "AA12", "AA13", "AA14", "AA16", "AA17"],
}


def conta(a, fams):
    c = por_genoma[a]
    t = 0
    for f, n in c.items():
        base = re.split(r"[_]", f)[0]
        if base in fams:
            t += n
    return t


print("\n=== CAZy PER SUBSTRATE CLASS (mean per genome) ===")
cols = list(CLASSES)
print(f"{'grupo':<20}" + "".join(f"{c[:13]:>15}" for c in cols))
for g in ordem:
    gs = grupos[g]
    vals = [sum(conta(a, CLASSES[c]) for a in gs) / len(gs) for c in cols]
    print(f"{g:<20}" + "".join(f"{v:>15.2f}" for v in vals))

print("\n=== MOST FREQUENT FAMILIES PER CLADE (mean per genome) ===")
for g in ordem:
    gs = grupos[g]
    agg = Counter()
    for a in gs:
        agg.update(por_genoma[a])
    top = [(f, n/len(gs)) for f, n in agg.most_common(12)]
    print(f"  {g:<18}" + "  ".join(f"{f} ({n:.1f})" for f, n in top))

with open(f"{SAIDA}/cazy_por_genoma.tsv", "w") as out:
    out.write("accession\tgrupo\tfamilia\tn\n")
    for g in ordem:
        for a in grupos[g]:
            for f, n in sorted(por_genoma[a].items()):
                out.write(f"{a}\t{g}\t{f}\t{n}\n")
print(f"\ntabela: {SAIDA}/cazy_por_genoma.tsv")
print("\n>>> SCRIPT FINISHED <<<")
