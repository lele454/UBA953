#!/usr/bin/env python3
"""Phase B: functional annotation of the differential representatives (KO, Pfam, CAZy)."""
import glob, os, subprocess, sys
from collections import defaultdict, Counter

PROJ = "/home/mestre-leandro/uba953"
SAIDA = f"{PROJ}/11_funcao"
TRAB = "/var/tmp/uba953_anot/funcao"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
FAA = f"{PROJ}/10_pangenoma/representantes_diferenciais.faa"
os.makedirs(SAIDA, exist_ok=True)
os.makedirs(TRAB, exist_ok=True)
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")

if not os.path.exists(FAA):
    sys.exit(f"could not find {FAA} (run script 16 first)")
n_in = sum(1 for l in open(FAA) if l.startswith(">"))
print(f"{n_in} representantes diferenciais\n")


def ache(padroes, rotulo, pasta):
    for p in padroes:
        achados = sorted(glob.glob(p))
        if achados:
            print(f"  {rotulo}: {achados[0]}")
            return achados[0]
    print(f"  {rotulo}: NOT FOUND. Contents of {pasta}:")
    for x in sorted(glob.glob(f"{pasta}/*"))[:25]:
        print(f"      {os.path.basename(x)}")
    return None


print("=== bancos ===")
D = "/home/mestre-leandro/db"
hal = ache([f"{D}/kofam/profiles/prokaryote.hal", f"{D}/kofam/*/prokaryote.hal"],
           "kofam prokaryote.hal", f"{D}/kofam")
perfis = ache([f"{D}/kofam/profiles", f"{D}/kofam/*/profiles"],
              "kofam profiles/", f"{D}/kofam")
kolist = ache([f"{D}/kofam/ko_list", f"{D}/kofam/*/ko_list"],
              "kofam ko_list", f"{D}/kofam")
pfam = ache([f"{D}/pfam/Pfam-A.hmm", f"{D}/pfam/*/Pfam-A.hmm"],
            "Pfam-A.hmm", f"{D}/pfam")
cazy = ache([f"{D}/dbcan/dbCAN*.txt", f"{D}/dbcan/dbCAN*.hmm", f"{D}/dbcan/*.hmm"],
            "dbCAN HMM", f"{D}/dbcan")
print()

# ---------- hmmsearch ----------
def roda_hmm(hmm, nome, extra):
    saida = f"{TRAB}/{nome}.domtbl"
    if os.path.exists(saida) and os.path.getsize(saida) > 500:
        print(f"  {nome}: already exists")
        return saida
    if not os.path.exists(f"{hmm}.h3i"):
        print(f"  indexando {nome}...")
        subprocess.run([f"{ENV}/hmmpress", hmm], env=amb, check=False,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"  running hmmsearch {nome}...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch", "--domtblout", saida, "--cpu", "8"]
                   + extra + [hmm, FAA], env=amb, check=True,
                   stdout=subprocess.DEVNULL)
    return saida


print("=== hmmsearch ===")
dom_pfam = roda_hmm(pfam, "pfam", ["--cut_ga"]) if pfam else None
dom_cazy = roda_hmm(cazy, "cazy", ["-E", "1e-15"]) if cazy else None

# ---------- kofamscan ----------
ko_tab = f"{TRAB}/ko.tsv"
if perfis and kolist and not (os.path.exists(ko_tab) and os.path.getsize(ko_tab) > 100):
    print("\n=== kofamscan ===")
    cmd = [f"{ENV}/exec_annotation", "-o", ko_tab,
           "-p", hal if hal else perfis, "-k", kolist,
           "-f", "detail-tsv", "--no-report-unannotated",
           "--cpu", "8", "--tmp-dir", f"{TRAB}/kotmp", FAA]
    print("  running (10 to 30 min)...", flush=True)
    r = subprocess.run(cmd, env=amb)
    if r.returncode != 0:
        print(f"  exec_annotation falhou (codigo {r.returncode}); carrying on without KO")

# ---------- parse ----------
def melhor(domtbl, cob_min=0.0):
    out = {}
    if not domtbl or not os.path.exists(domtbl):
        return out
    for ln in open(domtbl):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 23:
            continue
        seq, hmm, ev = c[0], c[3], float(c[6])
        try:
            qlen, hf, ht = int(c[5]), int(c[15]), int(c[16])
        except ValueError:
            continue
        if qlen and (ht - hf) / qlen < cob_min:
            continue
        if seq not in out or ev < out[seq][1]:
            out[seq] = (hmm, ev)
    return {k: v[0] for k, v in out.items()}


p_pfam = melhor(dom_pfam)
p_cazy = melhor(dom_cazy, cob_min=0.35)
p_ko, ko_nome = {}, {}
if os.path.exists(ko_tab):
    for ln in open(ko_tab):
        if ln.startswith("#") or not ln.strip():
            continue
        c = ln.rstrip("\n").split("\t")
        if len(c) < 2 or not c[0].startswith("*"):
            continue
        seq, ko = c[1], c[2]
        if seq not in p_ko:
            p_ko[seq] = ko
            ko_nome[ko] = c[6] if len(c) > 6 else ""

print(f"\nanotados: Pfam {len(p_pfam)}/{n_in}, CAZy {len(p_cazy)}/{n_in}, "
      f"KO {len(p_ko)}/{n_in}")

# ---------- classes ----------
classe = {}
for ln in open(f"{PROJ}/10_pangenoma/familias_diferenciais.tsv"):
    if ln.startswith("representante"):
        continue
    c = ln.rstrip("\n").split("\t")
    classe[c[0]] = c[7]

CL = ["exclusiva_agua", "exclusiva_hosp", "enriquecida"]
for banco, mapa in (("Pfam", p_pfam), ("CAZy", p_cazy), ("KO", p_ko)):
    print(f"\n=== {banco}: most frequent per class ===")
    for cl in CL:
        rs = [r for r, v in classe.items() if v == cl]
        cnt = Counter(mapa[r] for r in rs if r in mapa)
        if not cnt:
            continue
        n_an = sum(cnt.values())
        topo = "  ".join(f"{k} ({v})" for k, v in cnt.most_common(8))
        print(f"  {cl:<16} {n_an:>4}/{len(rs):<5} {topo}")

# ---------- final table ----------
with open(f"{SAIDA}/representantes_anotados.tsv", "w") as out:
    out.write("representante\tclasse\tKO\tKO_nome\tPfam\tCAZy\n")
    for r in sorted(classe):
        k = p_ko.get(r, "")
        out.write(f"{r}\t{classe[r]}\t{k}\t{ko_nome.get(k, '')}"
                  f"\t{p_pfam.get(r, '')}\t{p_cazy.get(r, '')}\n")
print(f"\ntabela: {SAIDA}/representantes_anotados.tsv")
print("\n>>> SCRIPT FINISHED <<<")
