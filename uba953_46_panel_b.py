#!/usr/bin/env python3
"""Summary of relative abundance per environment, for panel 1b.

Columns read by name, from the real Sandpiper 2.1.1 schema:
  relative_abundance          relative abundance (%)
  taxon_name                  metagenome type ("gut metagenome", ...)
  eukaryotic_host_association "host" or "ecological"

Output: a small TSV with n, minimum, quartiles, median, maximum and p95 per
environment class, which is enough to draw boxes.
"""
import os, sys, glob, csv, re
from collections import defaultdict

DIR   = os.path.expanduser("~/uba953/19_sandpiper")
SAIDA = f"{DIR}/painel_b_resumo.tsv"

ROTULO = {"spyradosoma_runs": "Spyradosoma",
          "uba953_genero_runs": "Genus UBA953",
          "uba953_runs": "Family UBA953"}

CLASSES = [
    ("Gut",           [r"\bgut\b", r"\bfec", r"stool", r"rumen", r"intestin",
                       r"digestive", r"caec", r"cec[au]", r"manure"]),
    ("Freshwater",    [r"freshwater", r"fresh water", r"\blake", r"\briver",
                       r"pond", r"groundwater", r"aquifer", r"\baquatic",
                       r"wetland", r"\bbog\b", r"spring"]),
    ("Marine",        [r"marine", r"seawater", r"sea water", r"ocean", r"coral",
                       r"estuar", r"saline", r"hydrothermal", r"\breef"]),
    ("Soil/sediment", [r"\bsoil", r"sediment", r"peat", r"permafrost",
                       r"rhizosphere", r"terrestrial"]),
    ("Engineered",    [r"wastewater", r"waste water", r"sludge", r"bioreactor",
                       r"digester", r"compost", r"fermentation", r"\bfood\b",
                       r"industrial", r"drinking water", r"biofilter",
                       r"activated", r"\bbuilt\b", r"anaerobic"]),
]
PATS = [(c, [re.compile(p, re.I) for p in ps]) for c, ps in CLASSES]


def classe(nome):
    for c, ps in PATS:
        if any(p.search(nome) for p in ps):
            return c
    return "Other"


def quantil(v, f):
    if not v:
        return float("nan")
    i = f * (len(v) - 1)
    lo, hi = int(i), min(int(i) + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


arqs = sorted(glob.glob(f"{DIR}/*.csv"))
if not arqs:
    sys.exit(f"[ERROR] no .csv in {DIR}")

por_classe = defaultdict(list)     # (taxon, classe) -> abundancias
por_nome   = defaultdict(int)      # taxon_name bruto -> n
por_host   = defaultdict(lambda: defaultdict(int))

for a in arqs:
    base = os.path.basename(a).rsplit(".", 1)[0]
    taxon = ROTULO.get(base, base)
    with open(a, newline="", errors="replace") as fh:
        r = csv.DictReader(fh)
        faltando = [c for c in ("relative_abundance", "taxon_name",
                                "eukaryotic_host_association")
                    if c not in (r.fieldnames or [])]
        if faltando:
            sys.exit(f"[ERROR] {base}: faltam colunas {faltando}\n"
                     f"       tem: {r.fieldnames}")
        n = 0
        for lin in r:
            try:
                v = float(lin["relative_abundance"])
            except (TypeError, ValueError):
                continue
            nome = (lin["taxon_name"] or "").strip()
            por_classe[(taxon, classe(nome))].append(v)
            por_nome[nome] += 1
            por_host[taxon][(lin["eukaryotic_host_association"] or "?").strip()] += 1
            n += 1
    print(f"{base}: {n} runs lidos  ->  {taxon}")

print("\n=== host contra ecological, direto da coluna do Sandpiper ===")
for t, d in por_host.items():
    tot = sum(d.values())
    print(f"  {t:<16} " + "  ".join(f"{k}={v} ({100*v/tot:.1f}%)"
                                     for k, v in sorted(d.items(), key=lambda x: -x[1])))

print("\n=== 30 most frequent metagenome types (check the mapping) ===")
for nome, n in sorted(por_nome.items(), key=lambda x: -x[1])[:30]:
    print(f"  {n:>6}  {classe(nome):<14} {nome[:58]}")
sem = sorted(((n, nm) for nm, n in por_nome.items() if classe(nm) == "Other"),
             reverse=True)[:15]
if sem:
    print("\n  the largest that fell into 'Other':")
    for n, nm in sem:
        print(f"      {n:>6}  {nm[:60]}")

with open(SAIDA, "w") as fh:
    fh.write("taxon\tclasse\tn\tmin\tq1\tmediana\tq3\tp95\tmax\n")
    print(f"\n=== summary per class ===\n{'taxon':<16}{'classe':<15}"
          f"{'n':>7}{'mediana':>10}{'q1':>9}{'q3':>9}{'max':>9}")
    for (t, c), v in sorted(por_classe.items()):
        v.sort()
        linha = (t, c, len(v), v[0], quantil(v, .25), quantil(v, .5),
                 quantil(v, .75), quantil(v, .95), v[-1])
        fh.write("\t".join(str(x) for x in linha) + "\n")
        print(f"{t:<16}{c:<15}{len(v):>7}{quantil(v,.5):>10.3f}"
              f"{quantil(v,.25):>9.3f}{quantil(v,.75):>9.3f}{v[-1]:>9.2f}")
print(f"\nescrito {SAIDA}")
print("\n>>> SCRIPT FINISHED <<<")
