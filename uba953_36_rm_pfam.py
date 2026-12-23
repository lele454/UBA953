#!/usr/bin/env python3
"""Confirms restriction-modification and CRISPR by Pfam domain."""
import gzip, os, re, subprocess, sys
from collections import defaultdict

PROJ="/home/mestre-leandro/uba953"; TRAB="/var/tmp/uba953_anot"
COMP=f"{TRAB}/competicao"; ENV="/home/mestre-leandro/micromamba/envs/gtotree/bin"
PFAM="/home/mestre-leandro/db/pfam/Pfam-A.hmm"; FAA=f"{TRAB}/bio/proteomas.faa"
SAIDA=f"{PROJ}/18_competicao"
amb=dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")
os.makedirs(COMP, exist_ok=True)

# ---------- 1. select domains by their Pfam descriptions ----------
cache=f"{SAIDA}/dominios_defesa.tsv"
sel={}
if os.path.exists(cache):
    for ln in open(cache):
        p=ln.rstrip("\n").split("\t")
        if len(p)>=2: sel[p[1]]=p[0]
else:
    print("reading the Pfam headers (1 to 3 min)...", flush=True)
    nome=None
    for ln in open(PFAM, errors="replace"):
        if ln.startswith("NAME "):
            nome=ln.split(None,1)[1].strip()
        elif ln.startswith("DESC ") and nome:
            d=ln.split(None,1)[1].strip().lower()
            cl=None
            if "crispr" in d or nome.startswith("Cas_") or nome.startswith("CRISPR"):
                cl="CRISPR"
            elif ("restriction" in d or nome.startswith("Hsd")
                  or "dna methylase" in d or "dna methyltransferase" in d
                  or "adenine-specific" in d or "cytosine-specific" in d
                  or "adenine specific" in d):
                cl="restricao"
            elif "ribosomal protein" in d:
                cl="ribossomo (ctrl)"
            if cl: sel[nome]=cl
            nome=None
    with open(cache,"w") as out:
        for n,c in sorted(sel.items()): out.write(f"{c}\t{n}\n")

porcl=defaultdict(list)
for n,c in sel.items(): porcl[c].append(n)
for c in sorted(porcl):
    print(f"  {c:<18}{len(porcl[c]):>4} domains: "
          f"{', '.join(sorted(porcl[c])[:8])}{' ...' if len(porcl[c])>8 else ''}")
if not sel: sys.exit("no domain selected")

# ---------- 2. extrair e buscar ----------
hmm=f"{COMP}/defesa_pfam.hmm"
if not os.path.exists(hmm):
    chaves=f"{COMP}/chaves_defesa.txt"
    open(chaves,"w").write("\n".join(sorted(sel))+"\n")
    r=subprocess.run([f"{ENV}/hmmfetch","-o",hmm,"-f",PFAM,chaves],
                     env=amb, capture_output=True, text=True)
    if r.returncode!=0 or not os.path.exists(hmm):
        print(f"  batch hmmfetch failed, trying one by one...")
        ok=[]
        with open(hmm,"w") as out:
            for n in sorted(sel):
                rr=subprocess.run([f"{ENV}/hmmfetch",PFAM,n], env=amb,
                                  capture_output=True, text=True)
                if rr.returncode==0 and rr.stdout.startswith("HMMER"):
                    out.write(rr.stdout); ok.append(n)
        print(f"  {len(ok)} of {len(sel)} extraidos")

tbl=f"{COMP}/defesa_pfam.tbl"
if not (os.path.exists(tbl) and os.path.getsize(tbl)>500):
    print("\nrodando hmmsearch...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch","--tblout",tbl,"--cpu","8","--cut_ga",
                    hmm,FAA], env=amb, check=True, stdout=subprocess.DEVNULL)

cont=defaultdict(lambda: defaultdict(int))
for ln in open(tbl):
    if ln.startswith("#"): continue
    c=ln.split()
    if len(c)>3: cont[c[0].split("|")[0]][c[2]]+=1

# ---------- 3. per clade ----------
clado={}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz","rt",
               encoding="utf-8",errors="replace") as fh:
    cab=fh.readline().rstrip("\n").split("\t"); i={c:k for k,c in enumerate(cab)}
    for ln in fh:
        p=ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]: continue
        a=p[0][3:] if p[0][:3] in ("GB_","RS_") else p[0]
        clado[a]=dict(y.split("__",1) for y in p[i["gtdb_taxonomy"]].split(";")).get("g","?")
hab={}
ch=f"{PROJ}/09_ancestral/habitat_externos.tsv"
if os.path.exists(ch):
    for ln in open(ch):
        if ln.startswith("accession"): continue
        p=ln.rstrip("\n").split("\t"); hab[p[0]]=f"EXT:{p[2]}"

grupos=defaultdict(list)
for a in cont: grupos[clado.get(a) or hab.get(a,"?")].append(a)
ORD=["Spyradosoma","CALNBE01","CAMFKE01","UBA8828","UBA953"]
ordem=[g for g in ORD if g in grupos]+sorted(g for g in grupos if g not in ORD)
cols=sorted(porcl)

print(f"\n=== MEAN COPIES PER GENOME ===")
print(f"{'grupo':<20}{'n':>4}" + "".join(f"{c[:16]:>18}" for c in cols))
for g in ordem:
    gs=grupos[g]
    print(f"{g:<20}{len(gs):>4}" + "".join(
        f"{sum(sum(cont[a].get(d,0) for d in porcl[c]) for a in gs)/len(gs):>18.1f}"
        for c in cols))

print(f"\n=== MOST FREQUENT RESTRICTION DOMAINS, PER GROUP ===")
for g in ordem:
    gs=grupos[g]
    agg=defaultdict(float)
    for d in porcl.get("restricao", []):
        v=sum(cont[a].get(d,0) for a in gs)/len(gs)
        if v: agg[d]=v
    top=sorted(agg.items(), key=lambda t:-t[1])[:6]
    print(f"  {g:<20}" + ("  ".join(f"{d} ({v:.1f})" for d,v in top) or "none"))
print("\n>>> SCRIPT FINISHED <<<")
