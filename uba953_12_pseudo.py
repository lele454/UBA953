#!/usr/bin/env python3
"""Long intergenic spacers vs outgroup proteins (DIAMOND blastx)."""
import glob, gzip, math, os, shutil, statistics as st, subprocess, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
TRAB = "/var/tmp/uba953_anot"
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
AGUA, HOSP = {"UBA953", "UBA8828"}, {"Spyradosoma", "CALNBE01", "CAMFKE01"}
MIN_CONTIG, MIN_ESP, MAX_ESP = 20000, 200, 3000

prodigal = shutil.which("prodigal") or \
    "/home/mestre-leandro/micromamba/envs/prokka/bin/prodigal"
diamond = shutil.which("diamond") or \
    "/home/mestre-leandro/micromamba/envs/diamond/bin/diamond"
for b in (prodigal, diamond):
    if not os.path.exists(b):
        sys.exit(f"not found: {b}")

os.makedirs(f"{TRAB}/ext_faa", exist_ok=True)


def le_fasta(cam):
    seqs, nome, buf = {}, None, []
    with open(cam) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if nome:
                    seqs[nome] = "".join(buf)
                nome, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if nome:
        seqs[nome] = "".join(buf)
    return seqs


# ---------- 1. protein database of the outgroup genomes ----------
ext = sorted(glob.glob(f"{PROJ}/05_filogenia/fna/*.fna")) or \
      sorted(glob.glob(f"{PROJ}/05_filogenia/*/*.fna"))
if not ext:
    sys.exit(f"could not find the outgroup .fna files at {PROJ}/05_filogenia/")
print(f"{len(ext)} outgroup genomes")

dmnd = f"{TRAB}/externos.dmnd"
if not os.path.exists(dmnd):
    def anota_ext(cam):
        alvo = f"{TRAB}/ext_faa/{os.path.basename(cam)[:-4]}.faa"
        if not (os.path.exists(alvo) and os.path.getsize(alvo) > 1000):
            subprocess.run([prodigal, "-i", cam, "-a", alvo, "-o", "/dev/null",
                            "-q"], check=True, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL)
        return alvo

    print("annotating the outgroup genomes...")
    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(anota_ext, ext))
    with open(f"{TRAB}/externos.faa", "w") as out:
        for k, cam in enumerate(sorted(glob.glob(f"{TRAB}/ext_faa/*.faa"))):
            for ln in open(cam):
                out.write(f">g{k}_{ln[1:]}" if ln.startswith(">") else ln)
    subprocess.run([diamond, "makedb", "--in", f"{TRAB}/externos.faa",
                    "-d", dmnd, "--quiet"], check=True)
print(f"database: {dmnd}")

# ---------- 2. target genomes ----------
def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

alvos, tamanho = {}, {}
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
        tamanho[acc] = f(p[i["genome_size"]]) or 0
alvos = {a: g for a, g in alvos.items()
         if os.path.exists(f"{TRAB}/gff/{a}.gff")}
if len(alvos) < 100:
    sys.exit(f"ABORTED: only {len(alvos)} gff in {TRAB}/gff. HD montado?")
print(f"{len(alvos)} target genomes\n")

# ---------- 3. extract the long spacers ----------
cons = {}   # acc -> (n_long, bp_long, n_rrna, bp_analysed)
fa = f"{TRAB}/espacadores.fna"
with open(fa, "w") as out:
    for n, (acc, clado) in enumerate(sorted(alvos.items()), 1):
        cds, tam = defaultdict(list), {}
        with open(f"{TRAB}/gff/{acc}.gff") as fh:
            for ln in fh:
                if ln.startswith("# Sequence Data:"):
                    L, sid = None, None
                    for campo in ln.split(";"):
                        if campo.startswith("seqlen="):
                            L = int(campo.split("=")[1])
                        if campo.startswith("seqhdr="):
                            sid = campo.split("=", 1)[1].strip().strip('"').split()[0]
                    if sid:
                        tam[sid] = L
                elif not ln.startswith("#"):
                    p = ln.split("\t")
                    if len(p) > 4 and p[2] == "CDS":
                        cds[p[0]].append((int(p[3]), int(p[4])))
        seqs = le_fasta(f"{PROJ}/03_genomes/fna/{acc}.fna")
        nl = bl = nr = ba = 0
        for sid, lst in cds.items():
            if tam.get(sid, 0) < MIN_CONTIG:
                continue
            ba += tam[sid]
            lst.sort()
            s = seqs.get(sid, "")
            for k in range(len(lst) - 1):
                ini, fim = lst[k][1] + 1, lst[k + 1][0] - 1
                d = fim - ini + 1
                if d > MAX_ESP:
                    nr += 1
                    continue
                if d < MIN_ESP:
                    continue
                trecho = s[ini - 1:fim]
                if len(trecho) < MIN_ESP:
                    continue
                nl += 1
                bl += d
                out.write(f">{acc}|{sid}|{ini}-{fim}|{d}\n{trecho}\n")
        cons[acc] = (nl, bl, nr, ba)
        if n % 50 == 0:
            print(f"  {n}/{len(alvos)}", flush=True)

tot = sum(v[0] for v in cons.values())
print(f"\n{tot} spacers between {MIN_ESP} e {MAX_ESP} bp; "
      f"{sum(v[2] for v in cons.values())} above {MAX_ESP} bp (probable rRNA), excluded")

# ---------- 4. DIAMOND ----------
tab = f"{TRAB}/espacadores_vs_externos.tsv"
print("\nrunning diamond blastx (sensitive)...")
subprocess.run([diamond, "blastx", "-q", fa, "-d", dmnd, "-o", tab,
                "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
                "evalue", "bitscore", "--max-target-seqs", "1",
                "--evalue", "1e-5", "--sensitive", "-p", "8", "--quiet"],
               check=True)

acertos, bp_acerto = defaultdict(int), defaultdict(int)
vistos = set()
for ln in open(tab):
    p = ln.split("\t")
    if p[0] in vistos:
        continue
    vistos.add(p[0])
    acc, _, _, d = p[0].split("|")
    acertos[acc] += 1
    bp_acerto[acc] += int(d)
print(f"{len(vistos)} spacers with protein homology "
      f"({100*len(vistos)/max(tot,1):.1f}% of the total)")

# ---------- 5. per clade ----------
def postos(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0]*len(v); i = 0
    while i < len(o):
        j = i
        while j+1 < len(o) and v[o[j+1]] == v[o[i]]:
            j += 1
        m = (i+j)/2 + 1
        for k in range(i, j+1):
            r[o[k]] = m
        i = j+1
    return r

def mw(a, b):
    n1, n2 = len(a), len(b); r = postos(a+b)
    U = sum(r[:n1]) - n1*(n1+1)/2; mu = n1*n2/2
    c = defaultdict(int)
    for x in a+b:
        c[x] += 1
    N = n1+n2
    sd = math.sqrt(n1*n2/12*((N+1) - sum(t**3-t for t in c.values())/(N*(N-1))))
    if sd == 0:
        return U, 1.0
    z = (abs(U-mu)-0.5)/sd
    return U, max(2*(1-0.5*math.erfc(-z/math.sqrt(2))), 1e-16)

met = {}
for acc, (nl, bl, nr, ba) in cons.items():
    if nl < 5 or ba == 0:
        continue
    mb = ba/1e6
    met[acc] = {"clado": alvos[acc],
                "frac": 100*acertos[acc]/nl,
                "por_mb": acertos[acc]/mb,
                "kb_mb": bp_acerto[acc]/1000/mb,
                "longos_mb": nl/mb}

print(f"\n=== PER CLADE (contigs >= {MIN_CONTIG//1000} kb) ===")
print(f"{'clado':<14}{'n':>4}{'espac/Mb':>11}{'% with hit':>11}"
      f"{'hits/Mb':>10}{'kb hit/Mb':>11}")
for c in ORDEM:
    s = [m for m in met.values() if m["clado"] == c]
    if not s:
        continue
    g = lambda k: sum(x[k] for x in s)/len(s)
    print(f"{c:<14}{len(s):>4}{g('longos_mb'):>11.1f}{g('frac'):>11.1f}"
          f"{g('por_mb'):>10.1f}{g('kb_mb'):>11.1f}")

print("\n=== FRESHWATER vs HOST ===")
for k, rot in (("frac", "% of spacers with a hit"),
               ("por_mb", "hits per Mb"), ("kb_mb", "kb with hit per Mb")):
    a = [m[k] for m in met.values() if m["clado"] in AGUA]
    h = [m[k] for m in met.values() if m["clado"] in HOSP]
    U, p = mw(a, h)
    print(f"{rot:<28} fresh {sum(a)/len(a):>7.2f} (n={len(a)})  "
          f"host {sum(h)/len(h):>7.2f} (n={len(h)})  p={p:.3g}")

os.makedirs(f"{PROJ}/08_pseudogenes", exist_ok=True)
with open(f"{PROJ}/08_pseudogenes/metricas_por_genoma.tsv", "w") as out:
    out.write("accession\tclado\tespac_por_mb\tfrac_com_hit\thits_por_mb\tkb_hit_por_mb\n")
    for acc, m in sorted(met.items()):
        out.write(f"{acc}\t{m['clado']}\t{m['longos_mb']:.2f}\t{m['frac']:.2f}"
                  f"\t{m['por_mb']:.2f}\t{m['kb_mb']:.2f}\n")
shutil.copy(tab, f"{PROJ}/08_pseudogenes/")
print(f"\ntables in {PROJ}/08_pseudogenes/")
print("\n>>> SCRIPT FINISHED <<<")
