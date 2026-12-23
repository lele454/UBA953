#!/usr/bin/env python3
"""Table 1 - census per clade of the family UBA953.
Usage: python3 table1.py [censo_por_genoma.tsv] [06_estreitamento/metricas_por_genoma.tsv]"""
import sys, collections, numpy as np

HOME = "/home/mestre-leandro/uba953"
CENSO = sys.argv[1] if len(sys.argv) > 1 else HOME + "/02_habitat/censo_por_genoma.tsv"
EST = sys.argv[2] if len(sys.argv) > 2 else HOME + "/06_estreitamento/metricas_por_genoma.tsv"
SAIDA = "table1.tsv"

NOVO = {"Spyradosoma": "Spyradosoma", "CALNBE01": "Rhamnosisoma",
        "CAMFKE01": "Sialidosoma", "UBA8828": "Tiphysoma", "UBA953": "Argosoma"}
GEN = ["Spyradosoma", "Rhamnosisoma", "Sialidosoma", "Tiphysoma", "Argosoma"]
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


Rc, Re = tsv(CENSO), tsv(EST)
GCD = {canon(r["accession"]): float(r["gc"]) for r in Re}
por = collections.defaultdict(list)
for r in Rc:
    por[NOVO[r["genero"]]].append(r)

linhas = []
for g in GEN:
    rs = por[g]
    tam = np.array([float(r["genome_size"]) / 1e6 for r in rs])
    gc = np.array([GCD[canon(r["accession"])] for r in rs if canon(r["accession"]) in GCD])
    cp = np.array([float(r["completeness"]) for r in rs])
    hb = collections.Counter(HAB[r["habitat"]] for r in rs)
    linhas.append((g, len(rs), sum(1 for r in rs if r["hq"] == "True"),
                   len({r["especie"] for r in rs}),
                   "%.2f (%.2f-%.2f)" % (np.median(tam), tam.min(), tam.max()),
                   "%.1f (%.1f-%.1f)" % (np.median(gc), gc.min(), gc.max()),
                   "%.1f" % np.median(cp),
                   len({r["bioproject"] for r in rs}),
                   "; ".join("%s %d" % (k, v) for k, v in hb.most_common())))

tot = [r for rs in por.values() for r in rs]
linhas.append(("Family", len(tot), sum(1 for r in tot if r["hq"] == "True"),
               len({r["especie"] for r in tot}), "-", "-", "-",
               len({r["bioproject"] for r in tot}), "-"))

cab = ["genus", "genomes", "high_quality", "species", "assembly_mb",
       "gc_pct", "completeness_pct", "bioprojects", "habitat"]
with open(SAIDA, "w") as fh:
    fh.write("\t".join(cab) + "\n")
    for l in linhas:
        fh.write("\t".join(str(x) for x in l) + "\n")

for l in linhas:
    print("%-14s %4s %4s %4s  %-20s %-20s %6s %4s  %s" % l)
soma = sum(l[7] for l in linhas[:-1])
print("\nBioProjects summed per genus: %d; distinct in the family: %d "
      "(some projects sample more than one genus)" % (soma, linhas[-1][7]))
print("written", SAIDA)
