#!/usr/bin/env python3
"""Phylogenomics of UBA953 with Opitutales outgroups.

Tests whether the partition suggested by AAI (the UBA953+UBA8828 block vs
Spyradosoma vs CALNBE01/CAMFKE01) corresponds to monophyletic clades, and where
the family sits among the neighbouring families of the order. Resumable.

Usage: python3 scripts/uba953_04_phylogeny.py [path_to_bac120_metadata.tsv.gz]
"""
import csv, gzip, os, subprocess, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/Área de trabalho/Dark matter/UBA953"
FNA = os.path.join(PROJ, "03_genomes", "fna")
EST = os.path.join(PROJ, "04_estrutura")
OUT = os.path.join(PROJ, "05_filogenia")
THREADS = "4"
POR_FAMILIA = 3          # outgroups, one per neighbouring Opitutales family
os.makedirs(OUT, exist_ok=True)
EXT_FNA = os.path.join(OUT, "externos_fna")
os.makedirs(EXT_FNA, exist_ok=True)


def exige(prog):
    if subprocess.call(["which", prog], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL) != 0:
        sys.exit(f"ERROR: '{prog}' is not on PATH. Activate the environment that has it.")


def achar_metadata():
    if len(sys.argv) > 1 and os.path.exists(sys.argv[1]):
        return sys.argv[1]
    for raiz in [os.path.expanduser("~/Área de trabalho"), os.path.expanduser("~")]:
        for dirpath, _, nomes in os.walk(raiz):
            for n in nomes:
                if n.startswith("bac120_metadata") and n.endswith(".tsv.gz"):
                    return os.path.join(dirpath, n)
    sys.exit("ERROR: could not find bac120_metadata*.tsv.gz. Pass the path as an argument.")


def escolher_externos(caminho):
    """GTDB representatives of the other Opitutales families + Puniceicoccales."""
    cand = defaultdict(list)
    with gzip.open(caminho, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        i_tax, i_acc = i["gtdb_taxonomy"], i["accession"]
        i_rep = i.get("gtdb_representative")
        i_comp = i.get("checkm2_completeness", i.get("checkm_completeness"))
        i_cont = i.get("checkm2_contamination", i.get("checkm_contamination"))
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            tax = p[i_tax]
            if "o__Opitutales" not in tax and "o__Puniceicoccales" not in tax:
                continue
            if "f__UBA953" in tax:
                continue
            if i_rep is not None and p[i_rep] != "t":
                continue
            try:
                comp, cont = float(p[i_comp]), float(p[i_cont])
            except (TypeError, ValueError):
                continue
            if comp < 90 or cont > 5:
                continue
            fam = dict(x.split("__", 1) for x in tax.split(";")).get("f", "") or "sem_familia"
            cand[fam].append((comp - 5 * cont, p[i_acc][3:], fam, tax))
    escolhidos = []
    for fam, lst in sorted(cand.items()):
        for s, acc, f, tax in sorted(lst, reverse=True)[:POR_FAMILIA]:
            escolhidos.append((acc, f))
    return escolhidos


def main():
    for p in ("datasets", "GToTree", "iqtree3"):
        if subprocess.call(["which", p], stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL) != 0:
            print(f"WARNING: '{p}' is not on PATH", flush=True)
    exige("datasets")

    # ---- 1. outgroups ----
    lista_ext = os.path.join(OUT, "externos.tsv")
    if not os.path.exists(lista_ext):
        print("--- 1/4 choosing outgroups ---", flush=True)
        ext = escolher_externos(achar_metadata())
        with open(lista_ext, "w") as fh:
            fh.write("accession\tfamilia\n")
            for acc, fam in ext:
                fh.write(f"{acc}\t{fam}\n")
    ext = [l.split("\t") for l in open(lista_ext).read().splitlines()[1:] if l]
    print(f"outgroups: {len(ext)} genomes from {len({f for _, f in ext})} families", flush=True)
    for fam in sorted({f for _, f in ext}):
        print(f"  {sum(1 for _, x in ext if x == fam):>2}  {fam}")

    if len([f for f in os.listdir(EXT_FNA) if f.endswith(".fna")]) < len(ext):
        print("--- downloading outgroups ---", flush=True)
        with open(os.path.join(OUT, "ext_acc.txt"), "w") as fh:
            fh.write("\n".join(a for a, _ in ext) + "\n")
        subprocess.run(["datasets", "download", "genome", "accession",
                        "--inputfile", os.path.join(OUT, "ext_acc.txt"),
                        "--dehydrated", "--include", "genome",
                        "--filename", os.path.join(OUT, "ext.zip")], check=True)
        subprocess.run(["unzip", "-oq", os.path.join(OUT, "ext.zip"), "-d", OUT], check=True)
        subprocess.run(["datasets", "rehydrate", "--directory", OUT,
                        "--max-workers", "4"], check=True)
        for dirpath, _, nomes in os.walk(os.path.join(OUT, "ncbi_dataset", "data")):
            for n in nomes:
                if n.endswith("_genomic.fna"):
                    acc = os.path.basename(dirpath)
                    alvo = os.path.join(EXT_FNA, acc + ".fna")
                    if not os.path.exists(alvo):
                        os.link(os.path.join(dirpath, n), alvo)

    # ---- 2. list for GToTree: 131 representatives + outgroups ----
    reps = []
    with open(os.path.join(EST, "clusters_especie.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            reps.append(r["representante"])
    alvo_lista = os.path.join(OUT, "genomas_arvore.txt")
    with open(alvo_lista, "w") as fh:
        for g in reps:
            fh.write(os.path.join(FNA, g + ".fna") + "\n")
        for f in sorted(os.listdir(EXT_FNA)):
            if f.endswith(".fna"):
                fh.write(os.path.join(EXT_FNA, f) + "\n")
    n_total = sum(1 for _ in open(alvo_lista))
    print(f"\ntotal in the tree: {n_total} genomes ({len(reps)} from the family)", flush=True)

    # ---- 3. GToTree ----
    dir_gt = os.path.join(OUT, "gtotree")
    aln = os.path.join(dir_gt, "Aligned_SCGs_mod_names.faa")
    if not os.path.exists(aln):
        aln = os.path.join(dir_gt, "Aligned_SCGs.faa")
    if not os.path.exists(aln):
        print("--- 2/4 GToTree (Bacteria SCG) ---", flush=True)
        subprocess.run(["GToTree", "-f", alvo_lista, "-H", "Bacteria",
                        "-j", THREADS, "-o", dir_gt], check=True)
        aln = os.path.join(dir_gt, "Aligned_SCGs_mod_names.faa")
        if not os.path.exists(aln):
            aln = os.path.join(dir_gt, "Aligned_SCGs.faa")
    else:
        print("--- 2/4 GToTree alignment already exists ---", flush=True)

    # ---- 4. IQ-TREE ----
    pref = os.path.join(OUT, "uba953_scg")
    if not os.path.exists(pref + ".treefile"):
        print("--- 3/4 IQ-TREE (ModelFinder + 1000 UFBoot) ---", flush=True)
        subprocess.run(["iqtree3", "-s", aln, "-m", "MFP", "-B", "1000",
                        "-alrt", "1000", "-T", THREADS, "--prefix", pref], check=True)
    else:
        print("--- 3/4 tree already exists ---", flush=True)

    print("\n--- 4/4 done ---")
    print(f"tree:          {pref}.treefile")
    print(f"alignment:     {aln}")
    print("\nOpen the tree and check three things:")
    print("  1. Do UBA953 + UBA8828 form a monophyletic clade?")
    print("  2. Does Spyradosoma come out as sister to that clade, or further out?")
    print("  3. Do CALNBE01 and CAMFKE01 fall inside or outside the freshwater block?")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
