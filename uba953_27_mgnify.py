#!/usr/bin/env python3
"""UBA953 in MGnify's genome catalogues: which biomes does it appear in?"""
import json, sys, time, urllib.parse, urllib.request
from collections import defaultdict

API = "https://www.ebi.ac.uk/metagenomics/api/v1"
ALVO = "UBA953"
SAIDA = "/home/mestre-leandro/uba953/15_mgnify"
import os
os.makedirs(SAIDA, exist_ok=True)


def pega(url, tent=3):
    for k in range(tent):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            if k == tent - 1:
                print(f"    falhou: {str(e)[:120]}")
            time.sleep(2)
    return None


# ---------- 1. catalogos ----------
print("=== GENOME CATALOGUES ===")
cats = []
url = f"{API}/genome-catalogues?page_size=100"
while url:
    d = pega(url)
    if not d:
        break
    for it in d.get("data", []):
        a = it.get("attributes", {})
        cats.append({"id": it.get("id"),
                     "nome": a.get("name", ""),
                     "biome": a.get("biome") or a.get("biome-name") or "",
                     "n": a.get("genome-count") or a.get("unclustered-genome-count")})
    url = (d.get("links") or {}).get("next")
if not cats:
    sys.exit("could not list the catalogues; the API may be down")
for c in cats:
    print(f"  {c['id']:<28}{str(c['n']):>8}  {c['nome'][:40]:<42}{c['biome']}")
print(f"\n{len(cats)} catalogos\n")

# ---------- 2. sonda quais filtros respondem ----------
print("=== SONDANDO FILTROS ===")
probe = cats[0]["id"]
formas = [
    ("lineage",  f"{API}/genomes?lineage=f__{ALVO}&page_size=1"),
    ("search",   f"{API}/genomes?search={ALVO}&page_size=1"),
    ("taxon_lineage", f"{API}/genomes?taxon_lineage=f__{ALVO}&page_size=1"),
    ("cat+search", f"{API}/genome-catalogues/{probe}/genomes?search={ALVO}&page_size=1"),
]
boas = []
for rot, u in formas:
    d = pega(u, tent=1)
    if d is None:
        print(f"  {rot:<16} error")
        continue
    n = (d.get("meta", {}).get("pagination", {}) or {}).get("count")
    tem = len(d.get("data", []))
    print(f"  {rot:<16} resposta ok, count={n}, itens={tem}")
    if tem:
        boas.append((rot, u.replace("&page_size=1", "")))
if not boas:
    print("\nNo filter returned a result. Two possibilities: the group is not")
    print("in MGnify's catalogues, or the filter changed name. Plan B is to")
    print("download each catalogue's metadata TSV from MGnify's FTP and grep")
    print("'f__UBA953' locally; tell me and I will set it up.")
    sys.exit(0)

# ---------- 3. consulta ----------
rot, base = boas[0]
print(f"\n=== QUERYING WITH THE FILTER '{rot}' ===")
achados, url = [], f"{base}&page_size=100"
pag = 0
while url and pag < 20:
    d = pega(url)
    if not d:
        break
    for it in d.get("data", []):
        a = it.get("attributes", {})
        lin = a.get("taxon-lineage") or a.get("taxon_lineage") or ""
        if ALVO not in lin:
            continue
        rel = (it.get("relationships") or {}).get("catalogue") or {}
        achados.append({
            "acc": it.get("id"),
            "lin": lin,
            "cat": ((rel.get("data") or {}) or {}).get("id", ""),
            "compl": a.get("completeness"),
            "cont": a.get("contamination"),
            "tipo": a.get("type", ""),
        })
    url = (d.get("links") or {}).get("next")
    pag += 1
    time.sleep(0.2)

print(f"{len(achados)} genomes with '{ALVO}' in the lineage\n")
if not achados:
    print("None. Within MGnify's catalogues the group does not appear,")
    print("which reinforces that it is a freshwater specialist and not a generalist.")
    sys.exit(0)

bioma = {c["id"]: (c["biome"] or c["nome"]) for c in cats}
porbioma = defaultdict(list)
for g in achados:
    porbioma[bioma.get(g["cat"], g["cat"] or "?")].append(g)

print(f"{'bioma / catalogo':<50}{'genomes':>9}")
for b, gs in sorted(porbioma.items(), key=lambda t: -len(t[1])):
    print(f"{b[:48]:<50}{len(gs):>9}")

print("\n=== LINHAGENS DISTINTAS ===")
lins = defaultdict(int)
for g in achados:
    lins[g["lin"]] += 1
for l, n in sorted(lins.items(), key=lambda t: -t[1])[:15]:
    print(f"  {n:>4}  {l[-110:]}")

with open(f"{SAIDA}/mgnify_genomas.tsv", "w") as out:
    out.write("accession\tcatalogo\tbioma\tcompletude\tcontaminacao\tlinhagem\n")
    for g in achados:
        out.write(f"{g['acc']}\t{g['cat']}\t{bioma.get(g['cat'],'')}"
                  f"\t{g['compl']}\t{g['cont']}\t{g['lin']}\n")
print(f"\ntabela: {SAIDA}/mgnify_genomas.tsv")
print("\n>>> SCRIPT FINISHED <<<")
