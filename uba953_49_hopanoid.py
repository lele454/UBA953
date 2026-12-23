#!/usr/bin/env python3
"""The hopanoid pathway, which was left out of script 48.

Hopanoids rigidify the membrane and are linked to acid and stress tolerance;
Verrucomicrobiota is a phylum notable for producing them. Script 48 caught only
hpnR and hpnP, which are modifying methylases -- the central gene of the
pathway, squalene-hopene cyclase, escaped my regex.

The search here is deliberately broad (squalene, hopen, hopanoid) and each KO is
reported individually, so as not to repeat the error of summing a group.
"""
import os, sys, glob, re, subprocess, urllib.request
from collections import defaultdict

BASE   = os.path.expanduser("~/uba953")
TMP    = "/var/tmp/uba953_anot/acido"
PERFIS = os.path.expanduser("~/db/kofam/profiles")
FAA    = "/var/tmp/uba953_anot/ader/familia.faa"
EXT    = "/var/tmp/uba953_anot/ader/externos.faa"
CENSO  = f"{BASE}/02_habitat/censo_por_genoma.tsv"
ORDEM  = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
THREADS = max(1, (os.cpu_count() or 2) - 2)
PADROES = [r"squalene", r"hopen", r"hopanoid",
           r"^rpl[A-Z]$", r"large subunit ribosomal protein L[0-9]+$"]


def falha(m):
    print(f"\n[ERROR] {m}", file=sys.stderr); sys.exit(1)

def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    return m.group(1) if m else x.strip()

os.makedirs(TMP, exist_ok=True)
lista = f"{TMP}/ko_list.txt"
if not os.path.exists(lista) or os.path.getsize(lista) < 10000:
    urllib.request.urlretrieve("https://rest.kegg.jp/list/ko", lista)
ko_desc = {}
for linha in open(lista, errors="replace"):
    p = linha.rstrip("\n").split("\t")
    if len(p) >= 2:
        ko_desc[p[0].replace("ko:", "")] = p[1]

pats = [re.compile(p, re.I) for p in PADROES]
sel = {ko: d for ko, d in ko_desc.items() if any(p.search(d) for p in pats)}
hop = {ko: d for ko, d in sel.items()
       if re.search(r"squalene|hopen|hopanoid", d, re.I)}
ctrl = {ko: d for ko, d in sel.items() if ko not in hop}
print(f"=== {len(hop)} squalene/hopanoid KOs ===")
for ko, d in sorted(hop.items()):
    print(f"  {ko}  {d[:76]}")
print(f"\n({len(ctrl)} KO ribossomais como controle)")
if not hop:
    falha("no hopanoid KO; has the KEGG list changed?")

hmm = f"{TMP}/hopanoide.hmm"
if not os.path.exists(hmm) or os.path.getsize(hmm) == 0:
    pres = [f"{PERFIS}/{k}.hmm" for k in sorted(sel)
            if os.path.exists(f"{PERFIS}/{k}.hmm")]
    falt = [k for k in sorted(hop) if not os.path.exists(f"{PERFIS}/{k}.hmm")]
    if falt:
        print(f"\nsem perfil KOfam: {', '.join(falt)}")
    with open(hmm, "wb") as out:
        for p in pres:
            out.write(open(p, "rb").read())
    print(f"perfis reunidos: {len(pres)}")

for rot, entrada, dom in (("familia", FAA, f"{TMP}/hop_fam.domtbl"),
                          ("outgroup", EXT, f"{TMP}/hop_ext.domtbl")):
    if os.path.exists(dom) and os.path.getsize(dom) > 0:
        continue
    print(f"hmmsearch em {rot}...")
    r = subprocess.run(["hmmsearch", "-E", "1e-5", "--cpu", str(THREADS),
                        "--domtblout", dom, "-o", "/dev/null", hmm, entrada],
                       capture_output=True, text=True)
    if r.returncode != 0:
        falha(f"hmmsearch em {rot} falhou: {r.stderr[-700:]}")

clado = {}
with open(CENSO, errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    ia, ic = cab.index("accession"), cab.index("genero")
    for linha in fh:
        p = linha.rstrip("\n").split("\t")
        if len(p) > max(ia, ic):
            g = p[ic].strip().replace("g__", "")
            if g in ORDEM:
                clado[canon(p[ia].strip())] = g

def conta(dom):
    vis = defaultdict(set)
    for linha in open(dom, errors="replace"):
        if linha.startswith("#"):
            continue
        p = linha.split()
        if len(p) >= 4:
            vis[(canon(p[0].split("|", 1)[0]), p[3].replace(".hmm", ""))].add(p[0])
    return {k: len(v) for k, v in vis.items()}

cf, ce = conta(f"{TMP}/hop_fam.domtbl"), conta(f"{TMP}/hop_ext.domtbl")
gen = defaultdict(list)
for cam in glob.glob("/var/tmp/uba953_anot/faa/*.faa"):
    a = canon(os.path.basename(cam))
    if a in clado:
        gen[clado[a]].append(a)
ext = [canon(os.path.basename(c))
       for c in glob.glob("/var/tmp/uba953_anot/ext_faa/*.faa")]

print(f"\n=== proteins per genome (mean) ===")
print(f"{'':<34}" + "".join(f"{c[:10]:>11}" for c in ORDEM) + f"{'outgroup':>11}")
for ko in sorted(hop):
    ve = [ce.get((a, ko), 0) for a in ext]
    vs = [[cf.get((a, ko), 0) for a in gen[c]] for c in ORDEM]
    if max([max(v) if v else 0 for v in vs] + [max(ve) if ve else 0]) == 0:
        continue
    rot = f"{ko} {ko_desc[ko].split(';')[0][:16]}"
    linha = f"{rot[:33]:<34}"
    for v in vs:
        linha += f"{(sum(v)/len(v) if v else float('nan')):>11.2f}"
    linha += f"{(sum(ve)/len(ve) if ve else float('nan')):>11.2f}"
    print(linha)

print(f"\n{'CONTROLE ribossomal (soma)':<34}", end="")
for c in ORDEM:
    v = [sum(cf.get((a, k), 0) for k in ctrl) for a in gen[c]]
    print(f"{(sum(v)/len(v) if v else float('nan')):>11.2f}", end="")
v = [sum(ce.get((a, k), 0) for k in ctrl) for a in ext]
print(f"{(sum(v)/len(v) if v else float('nan')):>11.2f}")

print(f"\n n: " + "  ".join(f"{c}={len(gen[c])}" for c in ORDEM) + f"  outgroup={len(ext)}")
print("\n>>> SCRIPT FINISHED <<<")
