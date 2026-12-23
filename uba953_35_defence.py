#!/usr/bin/env python3
"""Defence systems per clade, KOs selected by name."""
import glob, gzip, os, re, subprocess, sys, time, urllib.request
from collections import defaultdict

PROJ="/home/mestre-leandro/uba953"; TRAB="/var/tmp/uba953_anot"
COMP=f"{TRAB}/competicao"; KOFAM="/home/mestre-leandro/db/kofam"
ENV="/home/mestre-leandro/micromamba/envs/gtotree/bin"
SAIDA=f"{PROJ}/18_competicao"; FAA=f"{TRAB}/bio/proteomas.faa"
amb=dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")

CLASSES=[
 ("CRISPR-Cas", ("crispr","cas1","cas2","cas3","cas9","cas10","csm","cmr",
                 "cse","csy","csn","cascade")),
 ("restricao",  ("restriction enzyme","type i restriction","type ii restriction",
                 "type iii restriction","type iv restriction","hsds","hsdm","hsdr",
                 "site-specific dna-methyltransferase","adenine-specific methyl",
                 "cytosine-specific methyl")),
 ("toxina-anti",("antitoxin","toxin-antitoxin","mazf","mazg","relbe","rele",
                 "higb","higa","vapc","vapb","parde","pare","hipa","hicb","mqsr",
                 "phd/doc","ccdb","yoeb","yefm")),
 ("abortiva",   ("abortive infection",)),
 ("BREX/outros",("brex","pglz","pglx","dnd operon","dndb","dndc","dndd",
                 "wadjet","jetc","gabija","thoeris","zorya","septu","lamassu")),
 ("Sec (ctrl)", ("preprotein translocase","sec-independent protein translocase",
                 "signal recognition particle")),
]

cache=f"{SAIDA}/kos_defesa.tsv"
classe_kos=defaultdict(set)
if os.path.exists(cache):
    for ln in open(cache):
        p=ln.rstrip("\n").split("\t")
        if len(p)==2: classe_kos[p[0]].add(p[1])
else:
    print("downloading the KO names...", flush=True)
    txt=""
    for k in range(3):
        try:
            with urllib.request.urlopen("https://rest.kegg.jp/list/ko",
                                        timeout=120) as r:
                txt=r.read().decode("utf-8","replace"); break
        except Exception as e:
            print(f"  tentativa {k+1}: {str(e)[:100]}"); time.sleep(3)
    if not txt: sys.exit("could not download the KO list")
    for ln in txt.splitlines():
        p=ln.split("\t")
        if len(p)!=2: continue
        ko, nm = p[0].replace("ko:",""), p[1].lower()
        for cl, chaves in CLASSES:
            if any(c in nm for c in chaves):
                classe_kos[cl].add(ko); break
    with open(cache,"w") as out:
        for cl, ks in classe_kos.items():
            for k in sorted(ks): out.write(f"{cl}\t{k}\n")
for cl,_ in CLASSES:
    print(f"  {cl:<14}{len(classe_kos.get(cl,())):>4} KOs")
alvo=set().union(*classe_kos.values()) if classe_kos else set()
if not alvo: sys.exit("no KO selected")

pdir=f"{KOFAM}/profiles"
if not os.path.isdir(pdir):
    g=[x for x in glob.glob(f"{KOFAM}/*/profiles") if os.path.isdir(x)]
    pdir=g[0] if g else sys.exit("profiles/ ausente")
hmm=f"{COMP}/defesa.hmm"
if not os.path.exists(hmm):
    n=0
    with open(hmm,"w") as out:
        for ko in sorted(alvo):
            c=f"{pdir}/{ko}.hmm"
            if os.path.exists(c): out.write(open(c).read()); n+=1
    print(f"{n} perfis concatenados")

lim={}
kl=f"{KOFAM}/ko_list"
if not os.path.exists(kl):
    g=glob.glob(f"{KOFAM}/*/ko_list"); kl=g[0] if g else None
if kl:
    for ln in open(kl):
        p=ln.rstrip("\n").split("\t")
        if len(p)<3 or p[0]=="knum": continue
        try: lim[p[0]]=float(p[1])
        except ValueError: lim[p[0]]=None

tbl=f"{COMP}/defesa.tbl"
if not (os.path.exists(tbl) and os.path.getsize(tbl)>500):
    print("\nrodando hmmsearch...", flush=True)
    subprocess.run([f"{ENV}/hmmsearch","--tblout",tbl,"--cpu","8","-E","1e-5",
                    hmm,FAA], env=amb, check=True, stdout=subprocess.DEVNULL)

porgen=defaultdict(lambda: defaultdict(int))
for ln in open(tbl):
    if ln.startswith("#"): continue
    c=ln.split()
    if len(c)<6 or not re.match(r"K\d{5}", c[2]): continue
    try: score=float(c[5])
    except ValueError: continue
    t=lim.get(c[2])
    if t is not None and score<t: continue
    porgen[c[0].split("|")[0]][c[2]]+=1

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
for a in porgen: grupos[clado.get(a) or hab.get(a,"?")].append(a)
ORD=["Spyradosoma","CALNBE01","CAMFKE01","UBA8828","UBA953"]
ordem=[g for g in ORD if g in grupos]+sorted(g for g in grupos if g not in ORD)
cols=[c for c,_ in CLASSES if classe_kos.get(c)]

print(f"\n=== DISTINCT GENES (mean per genome) ===")
print(f"{'grupo':<20}{'n':>4}" + "".join(f"{c[:12]:>14}" for c in cols))
for g in ordem:
    gs=grupos[g]
    print(f"{g:<20}{len(gs):>4}" + "".join(
        f"{sum(len(set(porgen[a]) & classe_kos[c]) for a in gs)/len(gs):>14.1f}"
        for c in cols))
print(f"\n>>> SCRIPT FINISHED <<<")
