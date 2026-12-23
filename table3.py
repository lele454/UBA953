#!/usr/bin/env python3
"""Table 3 - biosynthetic autonomy per clade, canonical subset.

For each product it takes the BEST route among the alternatives KEGG lists: a
genome with one complete lysine pathway should not be penalised for the other
six lysine pathways it lacks. And it restricts the set to the 29 products a
bacterium of this group could make -- without that subset, plant, archaeal and
eukaryotic modules enter the denominator and dilute everything to ~26%.

Usage: python3 table3.py [completude_por_genoma.tsv] [modulos.tsv]
"""
import sys, collections, numpy as np

HOME = "/home/mestre-leandro/uba953/12_biossintese"
COMP = sys.argv[1] if len(sys.argv) > 1 else HOME + "/completude_por_genoma.tsv"
MOD = sys.argv[2] if len(sys.argv) > 2 else HOME + "/modulos.tsv"
SAIDA = "table3.tsv"

AA = {"Proline": ["M00015"],
      "Lysine": ["M00016", "M00525", "M00526", "M00527", "M00030", "M00031", "M00433"],
      "Methionine": ["M00017"], "Threonine": ["M00018"],
      "Valine/isoleucine": ["M00019", "M00535", "M00570"], "Serine": ["M00020"],
      "Cysteine": ["M00021", "M00338", "M00609"], "Tryptophan": ["M00023"],
      "Phenylalanine": ["M00024", "M00910"], "Tyrosine": ["M00025", "M00040"],
      "Histidine": ["M00026"], "Ornithine": ["M00028", "M00763"],
      "Arginine": ["M00844", "M00845"], "Leucine": ["M00432"]}
VIT = {"Menaquinone": ["M00116", "M00930", "M00931"], "Ubiquinone": ["M00117", "M00989"],
       "Coenzyme A": ["M00120", "M00914"], "Cobalamin": ["M00122", "M00924", "M00925"],
       "Biotin": ["M00123", "M00573", "M00577", "M00950"],
       "Pyridoxal-P": ["M00124", "M00916"], "Riboflavin": ["M00125"],
       "Folate (THF)": ["M00126", "M00840", "M00841"],
       "Thiamine": ["M00127", "M00895", "M00896", "M00897", "M00898"],
       "NAD": ["M00115", "M00912"], "Pantothenate": ["M00119", "M00913"],
       "Heme": ["M00121", "M00926", "M00847"],
       "Lipoic acid": ["M00881", "M00883", "M00884"],
       "Molybdenum cofactor": ["M00880"], "Glutathione": ["M00118"]}

GRUPOS = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953",
          "EXT:hospedeiro", "EXT:agua marinha", "EXT:agua doce",
          "EXT:sedimento", "EXT:solo"]
NOVO = {"Spyradosoma": "Spyradosoma", "CALNBE01": "Rhamnosisoma",
        "CAMFKE01": "Sialidosoma", "UBA8828": "Tiphysoma", "UBA953": "Argosoma",
        "EXT:hospedeiro": "Gut outgroups", "EXT:agua marinha": "Marine outgroups",
        "EXT:agua doce": "Freshwater outgroups", "EXT:sedimento": "Sediment outgroups",
        "EXT:solo": "Soil outgroups"}


def tsv(p):
    L = open(p).read().rstrip("\n").split("\n")
    c = L[0].split("\t")
    return [dict(zip(c, l.split("\t"))) for l in L[1:]]


R = tsv(COMP)
CLASSE = {}
for l in open(MOD).read().rstrip("\n").split("\n"):
    c = l.split("\t")
    CLASSE[c[0]] = c[2]

COMPL = collections.defaultdict(dict)
GRUPO = {}
for r in R:
    COMPL[r["accession"]][r["modulo"]] = float(r["completude"])
    GRUPO[r["accession"]] = r["grupo"]
print("%d genomes, %d modules in the file" % (len(GRUPO), len(CLASSE)))

falta = [m for d in (AA, VIT) for ms in d.values() for m in ms if m not in CLASSE]
if falta:
    print("ATTENTION, subset modules missing from the file:", falta)


def melhor(acc, mods):
    v = [COMPL[acc][m] for m in mods if m in COMPL[acc]]
    return max(v) if v else np.nan


linhas = []
for g in GRUPOS:
    accs = [a for a, gg in GRUPO.items() if gg == g]
    if not accs:
        continue
    a = np.mean([np.nanmean([melhor(x, ms) for ms in AA.values()]) for x in accs])
    v = np.mean([np.nanmean([melhor(x, ms) for ms in VIT.values()]) for x in accs])
    linhas.append((NOVO[g], len(accs), a, v))

with open(SAIDA, "w") as fh:
    fh.write("group\tn\tamino_acid_pct\tvitamin_pct\n")
    for nome, n, a, v in linhas:
        fh.write("%s\t%d\t%.1f\t%.1f\n" % (nome, n, a, v))

print("\n%-22s %3s %9s %9s" % ("Group", "n", "Amino ac.", "Vitamin"))
for nome, n, a, v in linhas:
    print("%-22s %3d %9.1f %9.1f" % (nome, n, a, v))

# control: product by product, Spyradosoma against the aquatic block
spy = [a for a, g in GRUPO.items() if g == "Spyradosoma"]
aqu = [a for a, g in GRUPO.items() if g in ("UBA8828", "UBA953")]
print("\nSpyradosoma vs the aquatic block, differences >= 30 points:")
for prod, ms in {**AA, **VIT}.items():
    s = np.nanmean([melhor(x, ms) for x in spy])
    q = np.nanmean([melhor(x, ms) for x in aqu])
    if abs(s - q) >= 30:
        print("  %-22s %5.1f vs %5.1f  delta %+.1f" % (prod, s, q, s - q))
print("\nwritten", SAIDA)
