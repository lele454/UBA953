#!/usr/bin/env python3
"""Origin of the mucin enzymes: horizontal transfer or internal innovation?"""
import glob, gzip, os, re, shutil, subprocess, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot"
MUC = f"{TRAB}/mucina"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA = f"{PROJ}/14_mucinase"
PROTEOMAS = f"{TRAB}/bio/proteomas.faa"
CAZY_TBL = f"{TRAB}/bio/cazy_proteomas.domtbl"
diamond = "/home/mestre-leandro/Downloads/uba953_bin/diamond"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(MUC, exist_ok=True)
os.makedirs(SAIDA, exist_ok=True)

REFS = {
    "Akkermansia muciniphila": "Verrucomicrobiota",
    "Bacteroides thetaiotaomicron": "Bacteroidota",
    "Bacteroides fragilis": "Bacteroidota",
    "Mediterraneibacter gnavus": "Bacillota",
    "Bifidobacterium bifidum": "Actinomycetota",
}
FAM = ["GH33", "GH29", "GH20", "GH95", "GH109"]

for b in (diamond, f"{ENV}/muscle", f"{ENV}/hmmsearch"):
    if not os.path.exists(b):
        sys.exit(f"not found: {b}")
fasttree = next((f"{ENV}/{n}" for n in ("FastTree", "fasttree", "FastTreeMP")
                 if os.path.exists(f"{ENV}/{n}")), None)
print(f"fasttree: {fasttree or 'missing (I will skip the trees)'}")

# ---------- 1. reference proteomes ----------
ref_faa = f"{MUC}/referencias.faa"
if not os.path.exists(ref_faa):
    for nome in REFS:
        alvo = f"{MUC}/{nome.split()[0][:4]}_{nome.split()[1][:6]}"
        if glob.glob(f"{alvo}/**/protein.faa", recursive=True):
            continue
        print(f"  baixando {nome}...", flush=True)
        z = f"{MUC}/tmp.zip"
        r = subprocess.run(["datasets", "download", "genome", "taxon", nome,
                            "--reference", "--include", "protein",
                            "--filename", z],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(z):
            print(f"    falhou: {r.stderr.strip()[:150]}")
            continue
        os.makedirs(alvo, exist_ok=True)
        subprocess.run(["unzip", "-oq", z, "-d", alvo], check=False)
        os.remove(z)
    n = 0
    with open(ref_faa, "w") as out:
        for nome in REFS:
            alvo = f"{MUC}/{nome.split()[0][:4]}_{nome.split()[1][:6]}"
            marca = nome.replace(" ", "_")
            for cam in glob.glob(f"{alvo}/**/protein.faa", recursive=True):
                for ln in open(cam):
                    if ln.startswith(">"):
                        n += 1
                        out.write(f">REF|{marca}|{ln[1:].split()[0]}\n")
                    else:
                        out.write(ln.replace("*", ""))
    print(f"{n} reference proteins")
n_ref = sum(1 for l in open(ref_faa) if l.startswith(">"))
taxa_ref = {ln.split("|")[1] for ln in open(ref_faa) if ln.startswith(">")}
print(f"referencias: {n_ref} proteins from {len(taxa_ref)} taxa: "
      f"{', '.join(sorted(taxa_ref))}\n")
if n_ref < 1000:
    sys.exit("poucas referencias baixadas; confira a rede e o 'datasets'")

# ---------- 2. CAZy in the references ----------
cazy_hmm = sorted(glob.glob("/home/mestre-leandro/db/dbcan/dbCAN*.txt")
                  + glob.glob("/home/mestre-leandro/db/dbcan/*.hmm"))[0]
ref_tbl = f"{MUC}/ref_cazy.domtbl"
if not (os.path.exists(ref_tbl) and os.path.getsize(ref_tbl) > 500):
    print("running dbCAN on the references...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch", "--domtblout", ref_tbl, "--cpu", "8",
                    "-E", "1e-15", cazy_hmm, ref_faa], env=amb, check=True,
                   stdout=subprocess.DEVNULL)


def le_cazy(tbl):
    melhor = {}
    for ln in open(tbl):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 23:
            continue
        try:
            qlen, hf, ht, ev = int(c[5]), int(c[15]), int(c[16]), float(c[6])
        except ValueError:
            continue
        if qlen and (ht - hf) / qlen < 0.35:
            continue
        fam = re.sub(r"\.hmm$", "", c[3]).split("_")[0]
        if c[0] not in melhor or ev < melhor[c[0]][1]:
            melhor[c[0]] = (fam, ev)
    return {k: v[0] for k, v in melhor.items()}


q_cazy, r_cazy = le_cazy(CAZY_TBL), le_cazy(ref_tbl)

# ---------- 3. clades ----------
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
INTESTINO = {"Spyradosoma", "CALNBE01", "CAMFKE01"}


def le_faa(cam):
    seqs, nome, buf = {}, None, []
    for ln in open(cam):
        if ln.startswith(">"):
            if nome:
                seqs[nome] = "".join(buf)
            nome, buf = ln[1:].strip(), []
        else:
            buf.append(ln.strip())
    if nome:
        seqs[nome] = "".join(buf)
    return seqs


sq, sr = le_faa(PROTEOMAS), le_faa(ref_faa)

# ---------- 4. reference database and best hit ----------
dmnd = f"{MUC}/ref.dmnd"
if not os.path.exists(dmnd):
    subprocess.run([diamond, "makedb", "--in", ref_faa, "-d", dmnd, "--quiet"],
                   check=True)
ext_dmnd = f"{TRAB}/externos_prot.dmnd"

alvos = {s: f for s, f in q_cazy.items() if f in FAM
         and clado.get(s.split("|")[0]) in INTESTINO}
print(f"{len(alvos)} glycan enzymes in the gut clades\n")
with open(f"{MUC}/consultas.faa", "w") as out:
    for s in alvos:
        out.write(f">{s}\n{sq[s]}\n")


def melhor_hit(db, rot):
    o = f"{MUC}/vs_{rot}.tsv"
    subprocess.run([diamond, "blastp", "-q", f"{MUC}/consultas.faa", "-d", db,
                    "-o", o, "--outfmt", "6", "qseqid", "sseqid", "pident",
                    "evalue", "--max-target-seqs", "1", "--evalue", "1e-5",
                    "--query-cover", "50", "--sensitive", "-p", "8", "--quiet"],
                   check=True)
    h = {}
    for ln in open(o):
        p = ln.split("\t")
        if p[0] not in h:
            h[p[0]] = (p[1], float(p[2]))
    return h


print("comparando contra referencias e contra Opitutales...")
h_ref = melhor_hit(dmnd, "ref")
h_ext = melhor_hit(ext_dmnd, "ext") if os.path.exists(ext_dmnd) else {}

print(f"\n{'familia':<8}{'n':>4}{'ident. ref':>12}{'ident. Opitutales':>20}"
      f"{'veredito':>26}")
resumo = []
for fam in FAM:
    qs = [s for s, f in alvos.items() if f == fam]
    if not qs:
        continue
    ir = [h_ref[s][1] for s in qs if s in h_ref]
    ie = [h_ext[s][1] for s in qs if s in h_ext]
    mr = sum(ir)/len(ir) if ir else 0
    me = sum(ie)/len(ie) if ie else 0
    if mr and mr > me + 10:
        v = "sugere transferencia"
    elif me and me > mr + 10:
        v = "sugere heranca interna"
    else:
        v = "indistinguivel"
    print(f"{fam:<8}{len(qs):>4}{mr:>12.1f}{me:>20.1f}{v:>26}")
    resumo.append((fam, qs))

print("\n=== NEAREST REFERENCE TAXON, PER FAMILY ===")
for fam, qs in resumo:
    cnt = defaultdict(int)
    for s in qs:
        if s in h_ref:
            cnt[h_ref[s][0].split("|")[1]] += 1
    if cnt:
        print(f"  {fam:<8}" + "   ".join(f"{k} ({v})" for k, v in
                                         sorted(cnt.items(), key=lambda t: -t[1])))

# ---------- 5. trees ----------
if fasttree:
    print("\n=== TREES ===")
    for fam, qs in resumo:
        fa = f"{MUC}/{fam}.faa"
        with open(fa, "w") as out:
            for s in qs:
                g = clado.get(s.split("|")[0], "?")
                out.write(f">{g}_{s.split('|')[-1][:14]}\n{sq[s]}\n")
            for s, f in r_cazy.items():
                if f == fam:
                    t = s.split("|")[1][:18]
                    out.write(f">REF_{t}_{s.split('|')[-1][:10]}\n{sr[s]}\n")
            for s, f in q_cazy.items():
                if f == fam and clado.get(s.split("|")[0]) not in INTESTINO:
                    g = clado.get(s.split("|")[0]) or "EXT"
                    out.write(f">{g}_{s.split('|')[-1][:14]}\n{sq[s]}\n")
        n = sum(1 for l in open(fa) if l.startswith(">"))
        if n < 4:
            print(f"  {fam}: so {n} sequences, skipping")
            continue
        aln, tre = f"{MUC}/{fam}.aln", f"{SAIDA}/{fam}.tree"
        subprocess.run([f"{ENV}/muscle", "-align", fa, "-output", aln],
                       env=amb, check=False, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        if not os.path.exists(aln):
            subprocess.run([f"{ENV}/muscle", "-in", fa, "-out", aln], env=amb,
                           check=False, stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL)
        if os.path.exists(aln):
            with open(tre, "w") as o:
                subprocess.run([fasttree, "-lg", aln], env=amb, check=False,
                               stdout=o, stderr=subprocess.DEVNULL)
            print(f"  {fam}: {n} sequences -> {tre}")

print(f"\nsaida em {SAIDA}")
print("\n>>> SCRIPT FINISHED <<<")
