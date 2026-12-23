#!/usr/bin/env python3
"""Distribution of intergenic spacers per clade, via prodigal."""
import gzip, os, shutil, statistics as st, subprocess, sys, math
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
TRAB = "/var/tmp/uba953_anot"
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
AGUA, HOSP = {"UBA953", "UBA8828"}, {"Spyradosoma", "CALNBE01"}
MIN_CONTIG = 20000

prodigal = shutil.which("prodigal") or \
    "/home/mestre-leandro/micromamba/envs/prokka/bin/prodigal"
if not os.path.exists(prodigal):
    sys.exit("prodigal not found")

os.makedirs(f"{TRAB}/gff", exist_ok=True)


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# --- list of HQ genomes with a clade ---
alvos = {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
    iC = i.get("checkm2_completeness", i.get("checkm_completeness"))
    iX = i.get("checkm2_contamination", i.get("checkm_contamination"))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        comp, cont = f(p[iC]), f(p[iX])
        if not comp or comp < 90 or (cont or 0) > 5:
            continue
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        tax = dict(x.split("__", 1) for x in p[i["gtdb_taxonomy"]].split(";"))
        alvos[acc] = tax.get("g", "?")

fna = {a: f"{PROJ}/03_genomes/fna/{a}.fna" for a in alvos}
faltam = [a for a, c in fna.items() if not os.path.exists(c)]
print(f"{len(alvos)} HQ genomes; {len(faltam)} with no .fna" +
      (f" ({faltam[:3]}...)" if faltam else ""))
alvos = {a: c for a, c in alvos.items() if os.path.exists(fna[a])}
if len(alvos) < 100:
    sys.exit(f"ABORTADO: so {len(alvos)} genomes reachable of {len(fna)}. "
             f"O HD externo esta montado? Confira: ls {PROJ}/03_genomes/fna | wc -l")


def roda(acc):
    saida = f"{TRAB}/gff/{acc}.gff"
    if os.path.exists(saida) and os.path.getsize(saida) > 1000:
        return acc
    subprocess.run([prodigal, "-i", fna[acc], "-f", "gff", "-o", saida,
                    "-q"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return acc


print("running prodigal...")
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, _ in enumerate(ex.map(roda, alvos), 1):
        if k % 25 == 0:
            print(f"  {k}/{len(alvos)}", flush=True)


# --- espacadores ---
def mede(acc, min_contig):
    cds, tam = defaultdict(list), {}
    with open(f"{TRAB}/gff/{acc}.gff") as fh:
        for ln in fh:
            if ln.startswith("# Sequence Data:"):
                for campo in ln.split(";"):
                    if campo.startswith("seqlen="):
                        atual_len = int(campo.split("=")[1])
                    if campo.startswith("seqhdr="):
                        atual_id = campo.split("=", 1)[1].strip().strip('"').split()[0]
                tam[atual_id] = atual_len
                continue
            if ln.startswith("#"):
                continue
            p = ln.split("\t")
            if len(p) > 4 and p[2] == "CDS":
                cds[p[0]].append((int(p[3]), int(p[4])))
    esp, cod, total = [], 0, 0
    for sid, lst in cds.items():
        L = tam.get(sid, 0)
        if L < min_contig:
            continue
        total += L
        lst.sort()
        for ini, fim in lst:
            cod += fim - ini + 1
        for k in range(len(lst) - 1):
            d = lst[k + 1][0] - lst[k][1] - 1
            if d >= 0:
                esp.append(d)
    if not esp or not total:
        return None
    return {"esp": esp, "mediana": st.median(esp),
            "longos": 100 * sum(1 for d in esp if d > 200) / len(esp),
            "ncod": 100 * (1 - cod / total)}


for rotulo, mc in (("ALL CONTIGS", 0), (f"CONTIGS >= {MIN_CONTIG//1000} kb", MIN_CONTIG)):
    print(f"\n=== {rotulo} ===")
    print(f"{'clado':<14}{'n':>4}{'median bp':>12}{'>200bp %':>10}{'non-cod %':>11}")
    guardado = {}
    for c in ORDEM:
        r = [mede(a, mc) for a, g in alvos.items() if g == c]
        r = [x for x in r if x]
        if not r:
            continue
        guardado[c] = r
        print(f"{c:<14}{len(r):>4}"
              f"{sum(x['mediana'] for x in r)/len(r):>12.1f}"
              f"{sum(x['longos'] for x in r)/len(r):>10.2f}"
              f"{sum(x['ncod'] for x in r)/len(r):>11.2f}")
    a = [x["mediana"] for c in AGUA for x in guardado.get(c, [])]
    h = [x["mediana"] for c in HOSP for x in guardado.get(c, [])]
    if a and h:
        print(f"  fresh {sum(a)/len(a):.1f} bp (n={len(a)})  vs  "
              f"host {sum(h)/len(h):.1f} bp (n={len(h)})  "
              f"dif={sum(h)/len(h)-sum(a)/len(a):+.1f} bp")

os.makedirs(f"{PROJ}/07_intergenico", exist_ok=True)
subprocess.run(["rsync", "-rt", "--no-perms", "--no-owner", "--no-group",
                f"{TRAB}/gff/", f"{PROJ}/07_intergenico/gff/"], check=False)
print(f"\ngff copied to {PROJ}/07_intergenico/gff/")
print("\n>>> SCRIPT FINISHED <<<")
