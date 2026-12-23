#!/usr/bin/env python3
"""Phase A: proteins, clustering into homolog families, differential prevalence."""
import glob, gzip, math, os, shutil, subprocess, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
TRAB = "/var/tmp/uba953_anot"
SAIDA = f"{PROJ}/10_pangenoma"
AGUA = {"UBA953", "UBA8828"}
HOSP = {"Spyradosoma", "CALNBE01", "CAMFKE01"}
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]

prodigal = "/home/mestre-leandro/micromamba/envs/gtotree/bin/prodigal"
mmseqs = "/home/mestre-leandro/micromamba/envs/ppang/bin/mmseqs"
for b in (prodigal, mmseqs):
    if not os.path.exists(b):
        sys.exit(f"not found: {b}")
os.makedirs(f"{TRAB}/faa", exist_ok=True)
os.makedirs(SAIDA, exist_ok=True)


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ---------- 1. target genomes ----------
clado, compl = {}, {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    iC = i.get("checkm2_completeness", i.get("checkm_completeness"))
    iX = i.get("checkm2_contamination", i.get("checkm_contamination"))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        c, x = f(p[iC]), f(p[iX])
        if not c or c < 90 or (x or 0) > 5:
            continue
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        tax = dict(y.split("__", 1) for y in p[i["gtdb_taxonomy"]].split(";"))
        clado[acc] = tax.get("g", "?"); compl[acc] = c

clado = {a: g for a, g in clado.items()
         if os.path.exists(f"{PROJ}/03_genomes/fna/{a}.fna")}
if len(clado) < 200:
    sys.exit(f"ABORTED: only {len(clado)} genomes reachable. Is the drive mounted?")
print(f"{len(clado)} HQ genomes")

# ---------- 2. proteins ----------
def anota(acc):
    alvo = f"{TRAB}/faa/{acc}.faa"
    if os.path.exists(alvo) and os.path.getsize(alvo) > 1000:
        return
    subprocess.run([prodigal, "-i", f"{PROJ}/03_genomes/fna/{acc}.fna",
                    "-a", alvo, "-o", "/dev/null", "-q"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

print("running prodigal (proteins)...")
with ThreadPoolExecutor(max_workers=8) as ex:
    for k, _ in enumerate(ex.map(anota, sorted(clado)), 1):
        if k % 50 == 0:
            print(f"  {k}/{len(clado)}", flush=True)

todas = f"{TRAB}/todas.faa"
n_prot = 0
with open(todas, "w") as out:
    for acc in sorted(clado):
        for ln in open(f"{TRAB}/faa/{acc}.faa"):
            if ln.startswith(">"):
                n_prot += 1
                out.write(f">{acc}|{ln[1:].split()[0]}\n")
            else:
                out.write(ln.replace("*", ""))
print(f"{n_prot} proteins in total")

# ---------- 3. clustering ----------
pref = f"{TRAB}/clust"
if not os.path.exists(f"{pref}_cluster.tsv"):
    print("\nclustering with mmseqs (min-seq-id 0.35, coverage 0.7)...")
    shutil.rmtree(f"{TRAB}/mmtmp", ignore_errors=True)
    subprocess.run([mmseqs, "easy-cluster", todas, pref, f"{TRAB}/mmtmp",
                    "--min-seq-id", "0.35", "-c", "0.7", "--cov-mode", "0",
                    "--cluster-mode", "0", "--threads", "8", "-v", "1"],
                   check=True)
    shutil.rmtree(f"{TRAB}/mmtmp", ignore_errors=True)

grupo = defaultdict(set)
for ln in open(f"{pref}_cluster.tsv"):
    rep, mem = ln.rstrip("\n").split("\t")
    grupo[rep].add(mem.split("|")[0])
print(f"\n{len(grupo)} homolog families")

# ---------- 4. pangenome structure ----------
N = len(clado)
nucleo = [r for r, s in grupo.items() if len(s) >= 0.95*N]
suave = [r for r, s in grupo.items() if 0.15*N <= len(s) < 0.95*N]
raro = [r for r, s in grupo.items() if len(s) < 0.15*N]
print(f"  core (>=95% of genomes):    {len(nucleo)}")
print(f"  accessory (15 to 95%):      {len(suave)}")
print(f"  rare (<15%):                {len(raro)}")

print(f"\n{'clado':<14}{'n':>4}{'mean families':>18}")
for c in ORDEM:
    gs = [a for a, g in clado.items() if g == c]
    if not gs:
        continue
    m = sum(sum(1 for s in grupo.values() if a in s) for a in gs) / len(gs)
    print(f"{c:<14}{len(gs):>4}{m:>18.0f}")

# ---------- 5. differential prevalence ----------
ga = [a for a, g in clado.items() if g in AGUA]
gh = [a for a, g in clado.items() if g in HOSP]
na, nh = len(ga), len(gh)
print(f"\nfreshwater n={na}   host n={nh}")


def lchoose(n, k):
    if k < 0 or k > n:
        return -1e18
    return (math.lgamma(n+1) - math.lgamma(k+1) - math.lgamma(n-k+1))


def fisher(a, b, c, d):
    """2x2: a=present fresh, b=absent fresh, c=present host, d=absent host"""
    n = a + b + c + d
    lc = lchoose(a+c, a) + lchoose(b+d, b) - lchoose(n, a+b)
    tot = 0.0
    for x in range(max(0, (a+c)-(b+d) if False else 0), min(a+c, a+b) + 1):
        l = lchoose(a+c, x) + lchoose(b+d, a+b-x) - lchoose(n, a+b)
        if l <= lc + 1e-9:
            tot += math.exp(l)
    return min(tot, 1.0)


res = []
for rep, s in grupo.items():
    pa = sum(1 for x in ga if x in s)
    ph = sum(1 for x in gh if x in s)
    fa, fh_ = pa/na, ph/nh
    if abs(fa - fh_) < 0.5:          # only large differences enter the test
        continue
    p = fisher(pa, na-pa, ph, nh-ph)
    res.append((rep, pa, ph, fa, fh_, p))

res.sort(key=lambda t: t[5])
m = len(res)
sig = []
for k, t in enumerate(res, 1):
    q = min(t[5]*m/k, 1.0)
    if q < 0.01:
        sig.append(t + (q,))
print(f"{m} families with a prevalence difference > 50 points; "
      f"{len(sig)} with q < 0.01")

so_agua = [t for t in sig if t[3] >= 0.90 and t[4] <= 0.10]
so_hosp = [t for t in sig if t[4] >= 0.90 and t[3] <= 0.10]
print(f"\n  present in >=90% of freshwater and <=10% of host: {len(so_agua)}")
print(f"  present in >=90% of host and <=10% of freshwater: {len(so_hosp)}")

with open(f"{SAIDA}/familias_diferenciais.tsv", "w") as out:
    out.write("representante\tn_agua\tn_hosp\tfreq_agua\tfreq_hosp\tp\tq\tclasse\n")
    for t in sig:
        cl = ("exclusiva_agua" if t[3] >= 0.90 and t[4] <= 0.10 else
              "exclusiva_hosp" if t[4] >= 0.90 and t[3] <= 0.10 else "enriquecida")
        out.write(f"{t[0]}\t{t[1]}\t{t[2]}\t{t[3]:.3f}\t{t[4]:.3f}"
                  f"\t{t[5]:.3g}\t{t[6]:.3g}\t{cl}\n")

alvos = {t[0] for t in sig}
mantem, escrevendo = False, 0
with open(f"{SAIDA}/representantes_diferenciais.faa", "w") as out:
    for ln in open(f"{pref}_rep_seq.fasta"):
        if ln.startswith(">"):
            mantem = ln[1:].split()[0] in alvos
            escrevendo += mantem
        if mantem:
            out.write(ln)
print(f"\n{escrevendo} sequences written to "
      f"{SAIDA}/representantes_diferenciais.faa (entrada da Fase B)")
print(f"table: {SAIDA}/familias_diferenciais.tsv")
print("\n>>> SCRIPT FINISHED <<<")
