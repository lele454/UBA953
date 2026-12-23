#!/usr/bin/env python3
"""Table 2 - proposed taxonomy for the family UBA953.

Names, ranks and diagnostic characters are curated (constant TAXA below, the
only place to edit). Counts, habitat and type-genome candidates come from the
census and the tree, so that the table cannot drift from the data.

Usage: python3 table2.py [censo_por_genoma.tsv] [arvore_202.treefile]
"""
import sys, re, collections, numpy as np

HOME = "/home/mestre-leandro/uba953"
CENSO = sys.argv[1] if len(sys.argv) > 1 else HOME + "/02_habitat/censo_por_genoma.tsv"
TREE = sys.argv[2] if len(sys.argv) > 2 else "/var/tmp/uba953tree/uba953_scg.treefile"
SAIDA = "table2.tsv"

NOVO = {"Spyradosoma": "Spyradosoma", "CALNBE01": "Rhamnosisoma",
        "CAMFKE01": "Sialidosoma", "UBA8828": "Tiphysoma", "UBA953": "Argosoma"}

# PROVISIONAL: type genome chosen by high completeness and low contamination
# among the high-quality ones. A nomenclatural decision, to be confirmed.
TIPO = {"Spyradosoma": "GCA_045535075.1", "Rhamnosisoma": "GCA_031269335.1",
        "Sialidosoma": "GCA_945957395.1", "Tiphysoma": "GCA_030831965.1",
        "Argosoma": "GCA_947479865.1"}

TAXA = [
    ("Spyradosomataceae", "family", "Spyradosoma", None,
     "Narrow circumscription: restricted to the type genus. Animal gut."),
    ("Spyradosoma", "genus (existing)", None, "Spyradosoma",
     "Animal gut. Largest restriction-modification repertoire in the family; "
     "hopanoid core absent (shc, hpnC, hpnD all zero); PEP-CTERM 18.4 per genome."),
    ("Rhamnosisomataceae fam. nov.", "family", "Rhamnosisoma", None,
     "Monogeneric as circumscribed here. Animal gut and soil."),
    ("Rhamnosisoma gen. nov.", "genus", None, "Rhamnosisoma",
     "Termite and other animal gut, one soil genome. GH78 and GH106 rhamnosidases; "
     "largest assemblies of the family (median 2.31 Mb)."),
    ("Sialidosoma gen. nov.", "genus, family incertae sedis", None, "Sialidosoma",
     "Fish gut. GH33 sialidase dominance. Single genome; topology places it sister "
     "to the aquatic block while AAI places it inside Rhamnosisoma's family."),
    ("Argosomataceae fam. nov.", "family", "Argosoma", None,
     "Two genera, Argosoma and Tiphysoma. Freshwater."),
    ("Argosoma gen. nov.", "genus", None, "Argosoma",
     "Freshwater lake and river. Highest coding density of the family (93.3%); "
     "fewest intergenic spacers (67 per Mb); PEP-CTERM collapsed to 1.6 per genome."),
    ("Tiphysoma gen. nov.", "genus", None, "Tiphysoma",
     "Freshwater, one estuarine and one wetland genome. Coding density 92.6%; "
     "highest GC of the family (median 68.5%)."),
]

HAB = {"agua doce - lago": "Freshwater", "agua doce - rio": "Freshwater",
       "agua (indef.)": "Freshwater", "agua marinha": "Marine",
       "estuario/costeiro": "Marine", "hospedeiro animal": "Host-associated",
       "solo": "Soil/sediment", "turfa/pantano": "Soil/sediment",
       "sedimento (indef.)": "Soil/sediment", "nao classificado": "Unclassified"}


def tsv(p):
    L = open(p).read().rstrip("\n").split("\n")
    c = L[0].split("\t")
    return [dict(zip(c, l.split("\t"))) for l in L[1:]]


def canon(a):
    return a[3:] if a[:3] in ("GB_", "RS_") else a


Rc = tsv(CENSO)
pontas = set(re.findall(r"[(,]\s*([A-Za-z0-9_.]+):", open(TREE).read()))
por = collections.defaultdict(list)
for r in Rc:
    por[NOVO[r["genero"]]].append(r)

INFO = {}
for g, rs in por.items():
    narv = sum(1 for r in rs if canon(r["accession"]) in pontas)
    esp = {r["especie"] for r in rs}
    esphq = {r["especie"] for r in rs if r["hq"] == "True"}
    hb = collections.Counter(HAB[r["habitat"]] for r in rs)
    INFO[g] = dict(tree=narv, especies=len(esp), esp_hq=len(esphq),
                   genomas=len(rs), habitat=hb.most_common(1)[0][0])
    t = TIPO[g]
    cand = [r for r in rs if canon(r["accession"]) == t]
    INFO[g]["tipo_ok"] = bool(cand) and cand[0]["hq"] == "True"
    INFO[g]["tipo_compl"] = float(cand[0]["completeness"]) if cand else float("nan")
    INFO[g]["tipo_cont"] = float(cand[0]["contamination"]) if cand else float("nan")

cab = ["taxon", "rank", "type_genus", "type_genome", "genomes_in_tree",
       "species_gtdb", "habitat", "diagnostic_characters"]
with open(SAIDA, "w") as fh:
    fh.write("\t".join(cab) + "\n")
    for nome, rank, tipogen, gen, diag in TAXA:
        i = INFO.get(gen, {})
        fh.write("\t".join([
            nome, rank, tipogen or "", TIPO.get(gen, "") if gen else "",
            str(i.get("tree", "")), str(i.get("especies", "")),
            i.get("habitat", ""), diag]) + "\n")

print("%-30s %-28s %-17s %5s %5s" % ("taxon", "rank", "type genome", "tree", "spp"))
for nome, rank, tipogen, gen, diag in TAXA:
    i = INFO.get(gen, {})
    print("%-30s %-28s %-17s %5s %5s" % (nome, rank, TIPO.get(gen, "-") if gen else "-",
                                         i.get("tree", "-"), i.get("especies", "-")))

print("\nType-genome candidates (PROVISIONAL):")
for g, t in TIPO.items():
    i = INFO[g]
    print("  %-14s %-17s compl %5.2f  cont %4.2f  high quality: %s"
          % (g, t, i["tipo_compl"], i["tipo_cont"], i["tipo_ok"]))

print("\nWARNINGS")
for g in ("Spyradosoma", "Rhamnosisoma", "Sialidosoma", "Tiphysoma", "Argosoma"):
    i = INFO[g]
    if i["especies"] != i["tree"]:
        print("  %s: %d species in the census but %d tips in the tree (%d missing); "
              "the criterion has to be stated in the Methods"
              % (g, i["especies"], i["tree"], i["especies"] - i["tree"]))
    if i["esp_hq"] < i["especies"] / 2:
        print("  %s: only %d of %d species have any high-quality genome"
              % (g, i["esp_hq"], i["especies"]))
print("\nwritten", SAIDA)
