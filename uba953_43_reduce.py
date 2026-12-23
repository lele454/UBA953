#!/usr/bin/env python3
"""
Builds a reduced alignment so the PMSF analysis fits in memory.

IQ-TREE's memory scales with taxa x sites x mixture classes: we measured
7.3 MB per taxon per class (29,466 MB with 202 taxa and C20; 15,455 with C10).
For ~7 GB with C10, 96 taxa fit.

Cut criterion: keeps ALL outgroups, because they are what determine the root and
the sister-group relationship -- the very question the mixture model exists to
answer here. It cuts only the family, by maximum divergence within each genus
(greedy max-min over patristic distance on the tree we already have), so that no
genus loses its depth.
"""
import os, sys, re, glob
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from uba953_24_read_trees import parse, dijkstra

BASE  = os.path.expanduser("~/uba953")
TREE  = "/var/tmp/uba953tree/uba953_scg.treefile"
ALN   = "/var/tmp/uba953tree/gtotree/Aligned_SCGs.faa"
SAIDA = "/var/tmp/uba953tree/reduzido.faa"
CENSO = f"{BASE}/02_habitat/censo_por_genoma.tsv"

# how many to keep per genus of the family
COTA = {"Spyradosoma": 5, "CALNBE01": 4, "CAMFKE01": 1, "UBA8828": 4, "UBA953": 4}


def falha(msg):
    print(f"\n[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    if m:
        return m.group(1)
    y = x
    for s in ("_genomic", "_protein", "_prodigal", ".faa", ".fna"):
        y = y.replace(s, "")
    return y.strip()


def ler_fasta(cam):
    if not os.path.exists(cam):
        falha(f"{cam} does not exist")
    seqs, nome, buf = {}, None, []
    for linha in open(cam, errors="replace"):
        if linha.startswith(">"):
            if nome:
                seqs[nome] = "".join(buf)
            nome = linha[1:].strip().split()[0]
            buf = []
        else:
            buf.append(linha.strip())
    if nome:
        seqs[nome] = "".join(buf)
    return seqs


def main():
    seqs = ler_fasta(ALN)
    comp = {len(s) for s in seqs.values()}
    print(f"alignment: {len(seqs)} sequences, {comp if len(comp)==1 else comp} colunas")
    if len(comp) != 1:
        falha("sequences of different lengths; this is not an alignment")
    ncol = comp.pop()

    # genus of each genome of the family
    if not os.path.exists(CENSO):
        falha(f"{CENSO} does not exist")
    genero = {}
    with open(CENSO, errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        ia, ic = cab.index("accession"), cab.index("genero")
        for linha in fh:
            p = linha.rstrip("\n").split("\t")
            if len(p) > max(ia, ic):
                g = p[ic].strip().replace("g__", "")
                if g in COTA:
                    genero[canon(p[ia].strip())] = g

    fam = defaultdict(list)
    ext = []
    for nome in seqs:
        g = genero.get(canon(nome))
        (fam[g].append(nome) if g else ext.append(nome))
    print("in the tree -> " + "  ".join(f"{g}={len(fam[g])}" for g in COTA)
          + f"  outgroup={len(ext)}")
    if not ext or not any(fam.values()):
        falha("could not separate family from outgroup; check the labels")

    # patristic distances from the existing tree
    if not os.path.exists(TREE):
        falha(f"{TREE} does not exist")
    txt = open(TREE).read().strip().rstrip(";")
    viz, rot = parse(txt)
    folhas = {rot[v]: v for v in viz if len(viz[v]) == 1 and rot[v]}
    print(f"tree: {len(folhas)} folhas")

    # matches tree label to alignment label by canonical accession
    por_canon = defaultdict(list)
    for r, v in folhas.items():
        por_canon[canon(r)].append(v)

    def no_de(nome):
        c = canon(nome)
        return por_canon[c][0] if por_canon.get(c) else None

    def guloso(nomes, k):
        """Max-min: starts from the two most distant, then always the one most
        distant from the set already chosen."""
        nomes = [n for n in nomes if no_de(n)]
        if len(nomes) <= k:
            return nomes
        d = {}
        for n in nomes:
            dd = dijkstra(viz, no_de(n))
            d[n] = {m: dd.get(no_de(m), 0.0) for m in nomes}
        a, b, melhor = nomes[0], nomes[1], -1.0
        for i, x in enumerate(nomes):
            for y in nomes[i + 1:]:
                if d[x][y] > melhor:
                    melhor, a, b = d[x][y], x, y
        sel = [a, b]
        while len(sel) < k:
            cand = max((n for n in nomes if n not in sel),
                       key=lambda n: min(d[n][s] for s in sel))
            sel.append(cand)
        return sel

    manter = list(ext)
    print("\nselection per genus (maximum divergence):")
    for g, k in COTA.items():
        esc = guloso(fam[g], k)
        manter.extend(esc)
        print(f"  {g:<14} {len(fam[g]):>3} -> {len(esc)}")
    manter = [n for n in seqs if n in set(manter)]   # preserva a ordem original

    with open(SAIDA, "w") as out:
        for n in manter:
            out.write(f">{n}\n")
            s = seqs[n]
            for i in range(0, len(s), 60):
                out.write(s[i:i + 60] + "\n")

    mb = 7.3 * len(manter)
    print(f"\nescrito {SAIDA}: {len(manter)} taxons, {ncol} colunas")
    print(f"memoria estimada: C10 ~{mb*10/1000:.1f} GB   C20 ~{mb*20/1000:.1f} GB")
    print(f"""
Next two commands:

  # 1) quick guide tree over the reduced set (minutes, little memory)
  iqtree3 -s {SAIDA} -m LG+F+G -T 8 \\
      --prefix /var/tmp/uba953tree/guia_red --redo

  # 2) PMSF with C10 over the guide tree
  nohup iqtree3 -s {SAIDA} -m LG+C10+F+G \\
      -ft /var/tmp/uba953tree/guia_red.treefile -B 1000 -T 8 \\
      --prefix /var/tmp/uba953tree/pmsf_red --redo \\
      > /var/tmp/uba953tree/pmsf_red.log 2>&1 &
""")
    print(">>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
