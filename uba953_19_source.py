#!/usr/bin/env python3
"""Where each basal-clade genome comes from: project, host, source."""
import gzip, os, re, sys, time, urllib.parse, urllib.request
from collections import defaultdict, Counter

PROJ = "/home/mestre-leandro/uba953"
META = "/home/mestre-leandro/db/bac120_metadata.tsv.gz"
CACHE = f"{PROJ}/09_ancestral/fonte_basais.tsv"
EMAIL = os.environ.get("NCBI_EMAIL", "").strip()   # export NCBI_EMAIL=seu@email
if not EMAIL:
    print("WARNING: NCBI_EMAIL not set; NCBI asks for a contact on its queries")
BASAIS = {"Spyradosoma", "CALNBE01", "CAMFKE01"}
os.makedirs(f"{PROJ}/09_ancestral", exist_ok=True)


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


info = {}
with gzip.open(META, "rt", encoding="utf-8", errors="replace") as fh:
    cab = fh.readline().rstrip("\n").split("\t")
    i = {c: k for k, c in enumerate(cab)}
    iB, iP = i.get("ncbi_biosample"), i.get("ncbi_bioproject")
    iI = i.get("ncbi_isolation_source")
    iC = i.get("checkm2_completeness", i.get("checkm_completeness"))
    iX = i.get("checkm2_contamination", i.get("checkm_contamination"))
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        if "f__UBA953" not in p[i["gtdb_taxonomy"]]:
            continue
        tax = dict(y.split("__", 1) for y in p[i["gtdb_taxonomy"]].split(";"))
        g = tax.get("g", "?")
        if g not in BASAIS:
            continue
        c, x = f(p[iC]), f(p[iX])
        acc = p[0][3:] if p[0][:3] in ("GB_", "RS_") else p[0]
        info[acc] = {"clado": g,
                     "hq": bool(c and c >= 90 and (x or 0) <= 5),
                     "proj": (p[iP] if iP is not None else "").strip(),
                     "bs": (p[iB] if iB is not None else "").strip(),
                     "fonte": (p[iI] if iI is not None else "").strip(),
                     "host": "", "texto": ""}

print(f"{len(info)} genomes in the basal clades "
      f"({sum(1 for d in info.values() if d['hq'])} HQ)\n")

if os.path.exists(CACHE):
    print(f"usando cache {CACHE}")
    for ln in open(CACHE):
        if ln.startswith("accession"):
            continue
        p = ln.rstrip("\n").split("\t")
        if p[0] in info:
            info[p[0]]["host"] = p[4] if len(p) > 4 else ""
            info[p[0]]["texto"] = p[6] if len(p) > 6 else ""
else:
    ids = {d["bs"]: a for a, d in info.items() if d["bs"].startswith("SAM")}
    print(f"buscando {len(ids)} samples from Entrez...")
    lote = list(ids)
    for k in range(0, len(lote), 100):
        q = urllib.parse.urlencode({"db": "biosample", "id": ",".join(lote[k:k+100]),
                                    "rettype": "full", "retmode": "text",
                                    "tool": "uba953", "email": EMAIL})
        try:
            with urllib.request.urlopen(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + q,
                    timeout=120) as r:
                txt = r.read().decode("utf-8", "replace")
        except Exception as e:
            print(f"  batch failed {k}: {e}")
            time.sleep(3)
            continue
        atual = None
        bruto = defaultdict(list)
        for ln in txt.splitlines():
            m = re.search(r"Identifiers:.*BioSample:\s*(SAM\w+)", ln)
            if m:
                atual = m.group(1)
            elif atual and ("=" in ln or "/" in ln):
                bruto[atual].append(ln.strip())
        for bs, linhas in bruto.items():
            if bs not in ids:
                continue
            t = " ".join(linhas)
            a = ids[bs]
            info[a]["texto"] = t[:600]
            mh = re.search(r'/host(?: scientific name)?="([^"]+)"', t)
            if mh:
                info[a]["host"] = mh.group(1)
        time.sleep(0.4)

    pend = {d["bs"]: a for a, d in info.items()
            if not d["texto"].strip() and d["bs"].startswith("SAM")}
    if pend:
        print(f"buscando {len(pend)} from ENA...")
        campos = ("sample_accession,description,isolation_source,host,"
                  "host_scientific_name,host_body_site,environment_biome,"
                  "environment_feature,environment_material,country")
        lote = list(pend)
        for k in range(0, len(lote), 50):
            url = ("https://www.ebi.ac.uk/ena/portal/api/search?result=sample"
                   f"&includeAccessions={','.join(lote[k:k+50])}"
                   f"&fields={campos}&format=tsv&limit=0")
            try:
                with urllib.request.urlopen(url, timeout=120) as r:
                    tsv = r.read().decode("utf-8", "replace").splitlines()
            except Exception as e:
                print(f"  ENA batch failed {k}: {e}")
                continue
            if not tsv:
                continue
            cols = tsv[0].split("\t")
            for ln in tsv[1:]:
                c = ln.split("\t")
                if not c or c[0] not in pend:
                    continue
                a = pend[c[0]]
                d = dict(zip(cols, c))
                info[a]["texto"] = " ".join(
                    v for kk, v in d.items()
                    if kk != "sample_accession" and v
                    and v.lower() != "not collected")[:600]
                info[a]["host"] = (d.get("host_scientific_name")
                                   or d.get("host") or info[a]["host"])

    with open(CACHE, "w") as out:
        out.write("accession\tclado\thq\tbioproject\thost\tfonte\ttexto\n")
        for a, d in sorted(info.items()):
            out.write(f"{a}\t{d['clado']}\t{int(d['hq'])}\t{d['proj']}\t{d['host']}"
                      f"\t{d['fonte']}\t{d['texto']}\n")
    print(f"cache written to {CACHE}")


def norm_host(d):
    h = (d["host"] or "").strip()
    if h and h.lower() not in ("missing", "not applicable", "none", "na"):
        return h
    t = (d["texto"] + " " + d["fonte"]).lower()
    for chave, nome in (("gallus", "Gallus gallus"), ("chicken", "Gallus gallus"),
                        ("sus scrofa", "Sus scrofa"), ("pig", "Sus scrofa"),
                        ("swine", "Sus scrofa"), ("bos taurus", "Bos taurus"),
                        ("cattle", "Bos taurus"), ("bovine", "Bos taurus"),
                        ("homo sapiens", "Homo sapiens"), ("human", "Homo sapiens"),
                        ("mus musculus", "Mus musculus"), ("mouse", "Mus musculus"),
                        ("ovis", "Ovis aries"), ("sheep", "Ovis aries"),
                        ("capra", "Capra hircus"), ("goat", "Capra hircus"),
                        ("termite", "termite"), ("turkey", "Meleagris gallopavo"),
                        ("duck", "Anas sp."), ("salmo", "Salmo salar"),
                        ("fish", "fish")):
        if chave in t:
            return nome
    if any(k in t for k in ("soil", "sediment", "water", "lake", "river", "marine")):
        return "AMBIENTAL"
    return "?"


for a, d in info.items():
    d["hostn"] = norm_host(d)

print("\n=== PER CLADE ===")
print(f"{'clado':<14}{'n':>4}{'HQ':>5}{'projetos':>11}{'hospedeiros':>14}")
for c in sorted(BASAIS):
    gs = [d for d in info.values() if d["clado"] == c]
    if not gs:
        continue
    proj = {d["proj"] for d in gs if d["proj"]}
    hosts = {d["hostn"] for d in gs if d["hostn"] not in ("?", "AMBIENTAL")}
    print(f"{c:<14}{len(gs):>4}{sum(1 for d in gs if d['hq']):>5}"
          f"{len(proj):>11}{len(hosts):>14}")

print("\n=== HOST x CLADE ===")
for c in sorted(BASAIS):
    cnt = Counter(d["hostn"] for d in info.values() if d["clado"] == c)
    if not cnt:
        continue
    print(f"  {c:<14}" + "   ".join(f"{k}:{v}" for k, v in cnt.most_common()))

print("\n=== BIOPROJECT x CLADE ===")
for c in sorted(BASAIS):
    cnt = Counter(d["proj"] or "?" for d in info.values() if d["clado"] == c)
    if not cnt:
        continue
    print(f"  {c}")
    for k, v in cnt.most_common(8):
        print(f"      {k:<18}{v:>3}")

amb = [(a, d) for a, d in info.items() if d["hostn"] == "AMBIENTAL"]
if amb:
    print(f"\n=== {len(amb)} GENOMES WITH AN ENVIRONMENTAL SOURCE IN THE BASAL CLADES ===")
    for a, d in sorted(amb):
        print(f"  {a}  {d['clado']:<14}{(d['fonte'] or d['texto'])[:90]}")

desc = [(a, d) for a, d in info.items() if d["hostn"] == "?"]
if desc:
    print(f"\n=== {len(desc)} WITH NO RECOGNISED SOURCE ===")
    for a, d in sorted(desc)[:12]:
        print(f"  {a}  {d['clado']:<14}{(d['fonte'] or d['texto'])[:90]}")

print("\n>>> SCRIPT FINISHED <<<")
