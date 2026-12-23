#!/usr/bin/env python3
"""Where do the MGnify genomes fall inside the family?"""
import glob, json, os, subprocess, sys, time, urllib.request
from collections import defaultdict

PROJ = "/home/mestre-leandro/uba953"
TRAB = "/var/tmp/uba953_anot/mgnify"
API = "https://www.ebi.ac.uk/metagenomics/api/v1"
diamond = "/home/mestre-leandro/Downloads/uba953_bin/diamond"
prodigal = "/home/mestre-leandro/micromamba/envs/gtotree/bin/prodigal"
os.makedirs(f"{TRAB}/fna", exist_ok=True)
os.makedirs(f"{TRAB}/faa", exist_ok=True)

ACCS = {}
tsv = f"{PROJ}/15_mgnify/mgnify_uba953.tsv"
if not os.path.exists(tsv):
    sys.exit(f"could not find {tsv}")
for ln in open(tsv):
    if ln.startswith("accession"):
        continue
    p = ln.rstrip("\n").split("\t")
    ACCS[p[0]] = (p[2], p[6].split(";")[-2] if ";" in p[6] else "?")
print(f"{len(ACCS)} MGnify genomes\n")

# ---------- download ----------
for acc, (cat, gen) in ACCS.items():
    alvo = f"{TRAB}/fna/{acc}.fna"
    if os.path.exists(alvo) and os.path.getsize(alvo) > 10000:
        continue
    d = None
    for k in range(3):
        try:
            req = urllib.request.Request(f"{API}/genomes/{acc}/downloads",
                                         headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as r:
                d = json.loads(r.read().decode("utf-8", "replace"))
            break
        except Exception as e:
            if k == 2:
                print(f"  {acc}: falhou listar downloads: {str(e)[:100]}")
            time.sleep(2)
    if not d:
        continue
    url = None
    for it in d.get("data", []):
        rot = it.get("id", "")
        if rot.endswith(".fna") or "genomic" in rot.lower():
            url = (it.get("links") or {}).get("self")
            if url:
                break
    if not url:
        print(f"  {acc}: no .fna listed")
        continue
    try:
        urllib.request.urlretrieve(url, alvo)
        print(f"  {acc} baixado ({os.path.getsize(alvo)//1024} kB)")
    except Exception as e:
        print(f"  {acc}: download failed: {str(e)[:100]}")

baixados = [a for a in ACCS if os.path.exists(f"{TRAB}/fna/{a}.fna")
            and os.path.getsize(f"{TRAB}/fna/{a}.fna") > 10000]
print(f"\n{len(baixados)}/{len(ACCS)} genomes on disk")
if not baixados:
    sys.exit("nothing downloaded; the download endpoint may have changed")

# ---------- proteins ----------
for acc in baixados:
    alvo = f"{TRAB}/faa/{acc}.faa"
    if not (os.path.exists(alvo) and os.path.getsize(alvo) > 1000):
        subprocess.run([prodigal, "-i", f"{TRAB}/fna/{acc}.fna", "-a", alvo,
                        "-o", "/dev/null", "-q"], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

# ---------- references: 4 representatives per genus ----------
import gzip
clado = {}
with gzip.open("/home/mestre-leandro/db/bac120_metadata.tsv.gz", "rt",
               encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t"); i = {c: k for k, c in enumerate(cab)}
    iC = i.get("checkm2_completeness", i.get("checkm_completeness"))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        a = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        g = dict(y.split("__", 1)
                 for y in p[i["gtdb_taxonomy"]].split(";")).get("g", "?")
        try:
            c = float(p[iC])
        except (ValueError, TypeError):
            c = 0
        clado.setdefault(g, []).append((c, a))

refs = {}
for g, lst in clado.items():
    for c, a in sorted(lst, reverse=True):
        faa = f"/var/tmp/uba953_anot/faa/{a}.faa"
        if os.path.exists(faa):
            refs[a] = g
        if sum(1 for v in refs.values() if v == g) >= 4:
            break
print(f"{len(refs)} reference representatives: " +
      ", ".join(f"{g}={sum(1 for v in refs.values() if v == g)}"
                for g in sorted(set(refs.values()))))

combinado = f"{TRAB}/todos.faa"
with open(combinado, "w") as out:
    for a in baixados:
        for ln in open(f"{TRAB}/faa/{a}.faa"):
            out.write(f">{a}|{ln[1:].split()[0]}\n" if ln.startswith(">")
                      else ln.replace("*", ""))
    for a in refs:
        for ln in open(f"/var/tmp/uba953_anot/faa/{a}.faa"):
            out.write(f">{a}|{ln[1:].split()[0]}\n" if ln.startswith(">")
                      else ln.replace("*", ""))

db = f"{TRAB}/todos.dmnd"
subprocess.run([diamond, "makedb", "--in", combinado, "-d", db, "--quiet"],
               check=True)
tab = f"{TRAB}/rbh.tsv"
print("\nrodando diamond all-vs-all...", flush=True)
subprocess.run([diamond, "blastp", "-q", combinado, "-d", db, "-o", tab,
                "--outfmt", "6", "qseqid", "sseqid", "pident", "evalue",
                "--max-target-seqs", "500", "--evalue", "1e-5",
                "--query-cover", "50", "--subject-cover", "50",
                "-p", "8", "--quiet"], check=True)

melhor = defaultdict(dict)
for ln in open(tab):
    q, s, pid, _ = ln.rstrip("\n").split("\t")
    gq, gs = q.split("|")[0], s.split("|")[0]
    if gq == gs:
        continue
    at = melhor[(gq, gs)]
    if q not in at or float(pid) > at[q][1]:
        at[q] = (s, float(pid))


def aai(a, b):
    ab, ba = melhor.get((a, b), {}), melhor.get((b, a), {})
    vals = [v[1] for q, v in ab.items() if ba.get(v[0], ("", 0))[0] == q]
    return (sum(vals)/len(vals), len(vals)) if len(vals) >= 30 else (0, len(vals))


print(f"\n{'genoma MGnify':<16}{'catalogo':<26}" +
      "".join(f"{g[:9]:>11}" for g in sorted(set(refs.values()))))
gens = sorted(set(refs.values()))
for a in baixados:
    linha = []
    for g in gens:
        vs = [aai(a, r)[0] for r in refs if refs[r] == g]
        vs = [v for v in vs if v]
        linha.append(sum(vs)/len(vs) if vs else 0)
    melhor_g = gens[linha.index(max(linha))] if max(linha) else "?"
    print(f"{a:<16}{ACCS[a][0][:24]:<26}" +
          "".join(f"{v:>11.1f}" for v in linha) + f"   -> {melhor_g}")
print("\n>>> SCRIPT FINISHED <<<")
