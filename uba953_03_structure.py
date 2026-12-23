#!/usr/bin/env python3
"""Genomic structure of UBA953: ANI, species clusters and AAI between representatives.

Answers before annotation: how many real species exist, whether the GTDB genera
hold up, and whether the family is coherent under the 58-60% AAI criterion of
Min et al. 2023 for Opitutae. Resumes where it stopped if the outputs already exist.
"""
import csv, os, subprocess, sys
from collections import defaultdict

PROJ = "/home/mestre-leandro/Área de trabalho/Dark matter/UBA953"
FNA = os.path.join(PROJ, "03_genomes", "fna")
OUT = os.path.join(PROJ, "04_estrutura")
CENSO = os.path.join(PROJ, "02_habitat", "censo_por_genoma.tsv")
THREADS = "4"
LIMITE_ESPECIE = 95.0      # ANI
LIMITE_FAMILIA = 58.0      # AAI, Min et al. 2023
os.makedirs(OUT, exist_ok=True)


def exige(prog):
    if subprocess.call(["which", prog], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL) != 0:
        sys.exit(f"ERROR: '{prog}' is not on PATH. Activate the environment that has it "
                 f"(or: micromamba install -c bioconda {prog})")


def roda(cmd, **kw):
    print("  $ " + " ".join(cmd[:6]) + (" ..." if len(cmd) > 6 else ""), flush=True)
    subprocess.run(cmd, check=True, **kw)


def ler_censo():
    meta = {}
    with open(CENSO, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["accession"][3:]] = r          # strips GB_/RS_
    return meta


def main():
    for p in ("skani", "prodigal", "diamond"):
        exige(p)
    meta = ler_censo()
    fnas = sorted(f for f in os.listdir(FNA) if f.endswith(".fna"))
    print(f"{len(fnas)} genomes in {FNA}", flush=True)

    # ---- 1. ANI with skani ----
    lista = os.path.join(OUT, "lista_fna.txt")
    with open(lista, "w") as fh:
        for f in fnas:
            fh.write(os.path.join(FNA, f) + "\n")
    ani_tsv = os.path.join(OUT, "ani_sparse.tsv")
    if not os.path.exists(ani_tsv):
        print("--- 1/4 ANI (skani triangle) ---", flush=True)
        roda(["skani", "triangle", "-l", lista, "--sparse", "-t", THREADS, "-o", ani_tsv])
    else:
        print("--- 1/4 ANI already exists, skipping ---", flush=True)

    # ---- 2. species clusters (single linkage at 95% ANI) ----
    pai = {os.path.splitext(f)[0]: os.path.splitext(f)[0] for f in fnas}
    def raiz(x):
        while pai[x] != x:
            pai[x] = pai[pai[x]]
            x = pai[x]
        return x
    def une(a, b):
        ra, rb = raiz(a), raiz(b)
        if ra != rb:
            pai[rb] = ra

    def nome(p):
        return os.path.splitext(os.path.basename(p))[0]

    with open(ani_tsv) as fh:
        cab = fh.readline().split("\t")
        iq = cab.index("Query_file") if "Query_file" in cab else 0
        ir = cab.index("Ref_file") if "Ref_file" in cab else 1
        ia = cab.index("ANI") if "ANI" in cab else 2
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) <= max(iq, ir, ia):
                continue
            try:
                ani = float(p[ia])
            except ValueError:
                continue
            a, b = nome(p[iq]), nome(p[ir])
            if ani >= LIMITE_ESPECIE and a in pai and b in pai:
                une(a, b)

    clusters = defaultdict(list)
    for g in pai:
        clusters[raiz(g)].append(g)
    print(f"\nspecies clusters at {LIMITE_ESPECIE}% ANI: {len(clusters)}"
          f"   (GTDB said {len({m['especie'] for m in meta.values()})})", flush=True)

    def compl(g):
        try:
            return float(meta.get(g, {}).get("completeness") or 0)
        except ValueError:
            return 0.0
    reps = []
    with open(os.path.join(OUT, "clusters_especie.tsv"), "w") as fh:
        fh.write("cluster\trepresentante\tn_genomas\tgenero_gtdb\tespecie_gtdb\tmembros\n")
        for i, (r, membros) in enumerate(sorted(clusters.items(), key=lambda x: -len(x[1])), 1):
            rep = max(membros, key=compl)
            reps.append(rep)
            m = meta.get(rep, {})
            fh.write(f"c{i:03d}\t{rep}\t{len(membros)}\t{m.get('genero','')}\t"
                     f"{m.get('especie','')}\t{','.join(sorted(membros))}\n")
    print(f"representatives: {len(reps)}", flush=True)

    # ---- 3. proteomes of the representatives ----
    faa_dir = os.path.join(OUT, "faa")
    os.makedirs(faa_dir, exist_ok=True)
    print(f"\n--- 2/4 prodigal on {len(reps)} representatives ---", flush=True)
    for i, g in enumerate(reps, 1):
        alvo = os.path.join(faa_dir, g + ".faa")
        if os.path.exists(alvo) and os.path.getsize(alvo) > 0:
            continue
        subprocess.run(["prodigal", "-i", os.path.join(FNA, g + ".fna"),
                        "-a", alvo, "-p", "meta", "-q"],
                       check=True, stdout=subprocess.DEVNULL)
        if i % 20 == 0:
            print(f"  {i}/{len(reps)}", flush=True)

    # ---- 4. AAI by reciprocal best hits ----
    todos = os.path.join(OUT, "reps_todos.faa")
    if not os.path.exists(todos):
        with open(todos, "w") as out:
            for g in reps:
                with open(os.path.join(faa_dir, g + ".faa")) as fh:
                    for ln in fh:
                        out.write(f">{g}||{ln[1:].split()[0]}\n" if ln.startswith(">") else ln)
    dmnd = os.path.join(OUT, "reps.dmnd")
    if not os.path.exists(dmnd):
        print("\n--- 3/4 diamond makedb ---", flush=True)
        roda(["diamond", "makedb", "--in", todos, "-d", dmnd, "--quiet"])
    hits = os.path.join(OUT, "reps_vs_reps.tsv")
    if not os.path.exists(hits):
        print("--- 4/4 diamond blastp (all-vs-all) ---", flush=True)
        roda(["diamond", "blastp", "-q", todos, "-d", dmnd, "-o", hits,
              "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore",
              "-p", THREADS, "--max-target-seqs", "2000", "--evalue", "1e-5",
              "--query-cover", "50", "--subject-cover", "50", "--quiet"])

    melhor = {}
    with open(hits) as fh:
        for ln in fh:
            q, s, pid, _, _, bits = ln.rstrip("\n").split("\t")[:6]
            gq, gs = q.split("||")[0], s.split("||")[0]
            if gq == gs:
                continue
            k = (gq, gs, q)
            b = float(bits)
            if k not in melhor or b > melhor[k][0]:
                melhor[k] = (b, s, float(pid))

    por_par = defaultdict(dict)
    for (gq, gs, q), (b, s, pid) in melhor.items():
        por_par[(gq, gs)][q] = (s, pid)
    aai = {}
    for (a, b) in list(por_par):
        if (b, a) not in por_par:
            continue
        ida = []
        for q, (s, pid) in por_par[(a, b)].items():
            volta = por_par[(b, a)].get(s)
            if volta and volta[0] == q:
                ida.append(pid)
        if len(ida) >= 30:
            aai[(a, b)] = sum(ida) / len(ida)

    with open(os.path.join(OUT, "aai_representantes.tsv"), "w") as fh:
        fh.write("genoma_a\tgenoma_b\taai\tgenero_a\tgenero_b\n")
        for (a, b), v in sorted(aai.items()):
            fh.write(f"{a}\t{b}\t{v:.2f}\t{meta.get(a,{}).get('genero','')}\t"
                     f"{meta.get(b,{}).get('genero','')}\n")

    print("\n=== AAI BETWEEN GTDB GENERA (mean; min in parentheses) ===")
    blocos = defaultdict(list)
    for (a, b), v in aai.items():
        ga, gb = meta.get(a, {}).get("genero", "?"), meta.get(b, {}).get("genero", "?")
        blocos[tuple(sorted((ga, gb)))].append(v)
    gens = sorted({g for par in blocos for g in par})
    print(f"{'':<14}" + "".join(f"{g[:12]:>16}" for g in gens))
    for ga in gens:
        linha = f"{ga[:13]:<14}"
        for gb in gens:
            v = blocos.get(tuple(sorted((ga, gb))))
            linha += f"{(sum(v)/len(v)):>10.1f} ({min(v):.0f})" if v else f"{'-':>16}"
        print(linha)

    if aai:
        mn = min(aai.values())
        abaixo = sum(1 for v in aai.values() if v < LIMITE_FAMILIA)
        print(f"\nminimum AAI in the family: {mn:.2f}%")
        print(f"pairs below {LIMITE_FAMILIA}%: {abaixo} de {len(aai)} "
              f"({100*abaixo/len(aai):.1f}%)")
        print("VERDICT: " + ("family coherent under the criterion of Min et al."
                              if mn >= LIMITE_FAMILIA else
                              "the family is NOT coherent at 58% - there is more than one family here"))

    print(f"\nOutputs in {OUT}")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
