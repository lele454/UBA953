#!/usr/bin/env python3
"""Pili, two-component systems and stress: Pfam domains, one by one."""
import gzip, os, subprocess
from collections import defaultdict

PROJ="/home/mestre-leandro/uba953"; TRAB="/var/tmp/uba953_anot"
MOT=f"{TRAB}/motilidade"; ENV="/home/mestre-leandro/micromamba/envs/gtotree/bin"
PFAM="/home/mestre-leandro/db/pfam/Pfam-A.hmm"; FAA=f"{TRAB}/bio/proteomas.faa"
amb=dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")

DOMS=["MCPsignal","CheW","CheR","CheB_methylest","Flagellin_N","FliS",
      "N_methyl","PilZ","T2SSE","Pilus_assembly","Fimbrial","HisKA","HATPase_c",
      "Response_reg","GGDEF","EAL","Catalase","AhpC-TSA","Sod_Fe_N","Sod_Cu",
      "Thioredoxin","Rubrerythrin","TonB_dep_Rec","SBP_bac_3","OmpA"]

os.makedirs(MOT, exist_ok=True)
hmm=f"{MOT}/doms2.hmm"
if not os.path.exists(hmm):
    ok=[]
    with open(hmm,"w") as out:
        for d in DOMS:
            r=subprocess.run([f"{ENV}/hmmfetch",PFAM,d], env=amb,
                             capture_output=True, text=True)
            if r.returncode==0 and r.stdout.startswith("HMMER"):
                out.write(r.stdout); ok.append(d)
    print(f"{len(ok)} domains extracted; not found: "
          f"{sorted(set(DOMS)-set(ok)) or 'none'}")

tbl=f"{MOT}/doms2.tbl"
if not (os.path.exists(tbl) and os.path.getsize(tbl)>500):
    print("running hmmsearch...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch","--tblout",tbl,"--cpu","8","--cut_ga",
                    hmm,FAA], env=amb, check=True, stdout=subprocess.DEVNULL)

cont=defaultdict(lambda: defaultdict(int))
for ln in open(tbl):
    if ln.startswith("#"): continue
    c=ln.split()
    if len(c)>3: cont[c[0].split("|")[0]][c[2]]+=1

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
usados=[d for d in DOMS if any(d in cont[a] for a in cont)]

print(f"\n{'grupo':<20}" + "".join(f"{d[:11]:>13}" for d in usados))
for g in ordem:
    gs=grupos[g]
    print(f"{g:<20}" + "".join(
        f"{sum(cont[a].get(d,0) for a in gs)/len(gs):>13.1f}" for d in usados))
print("\n>>> SCRIPT FINISHED <<<")
