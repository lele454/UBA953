#!/usr/bin/env python3
"""
Breaks down by domain the two groups that matter, and checks the mucin-binding
domains across the 77 outgroups.

Corrections relative to script 40:
  - ABSOLUTE count per genome, never per thousand proteins: the ribosomal
    control showed that the denominator injects 40% of spurious variation where
    the truth is 6%;
  - the unit is the CLADE, not the genome: 177 of the 190 freshwater genomes are
    UBA953, so a per-genome test treats 2 lineages as 190 replicates;
  - no statistical test. Five lineages allow description, not testing. Any p
    here would be phylogenetic pseudoreplication.
"""
import os, sys, glob, re
from collections import defaultdict

BASE   = os.path.expanduser("~/uba953")
SAIDA  = f"{BASE}/15_aderencia"
TMP    = "/var/tmp/uba953_anot/ader"
FAA    = "/var/tmp/uba953_anot/faa"
EXTFAA = "/var/tmp/uba953_anot/ext_faa"
ORDEM  = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]

# host-glycan binding domains, checked one by one
MUCINA = ["MucBP", "Mucin", "MUB", "Amuc_1100", "Muc_B2", "Mucin2_WxxW",
          "Lectin_C", "Lectin_leg-like", "F5_F8_type_C", "Gal_Lectin",
          "Fucose_bind", "SialidaseN", "Hemagglutinin", "Adhesin-E_2"]


def falha(msg):
    print(f"\n[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    if m:
        return m.group(1)
    y = x
    for suf in ("_genomic", "_protein", "_proteins", "_prodigal", ".faa", ".fna"):
        y = y.replace(suf, "")
    return y.strip()


def achar_habitat():
    """outgroup accession -> habitat, from script 15. Returns {} if not found."""
    for cam in sorted(glob.glob(f"{BASE}/09_ancestral/*.tsv")) + \
               sorted(glob.glob(f"{BASE}/**/*habitat*.tsv", recursive=True)):
        try:
            with open(cam, errors="replace") as fh:
                cab = fh.readline().rstrip("\n").split("\t")
                ih = next((i for i, h in enumerate(cab)
                           if re.search(r"habitat|estado|fonte|source|tipo", h, re.I)), None)
                if ih is None:
                    continue
                mapa = {}
                for linha in fh:
                    p = linha.rstrip("\n").split("\t")
                    if len(p) <= ih:
                        continue
                    a = canon(p[0].strip())
                    v = p[ih].strip()
                    if a and v:
                        mapa[a] = v
            if len(mapa) >= 40:
                print(f"outgroup habitat read from {cam}: {len(mapa)} entries")
                print(f"  values: {sorted(set(mapa.values()))[:12]}")
                return mapa
        except OSError:
            continue
    print("[warning] outgroup habitat table not found; "
          "the 77 outgroups enter pooled")
    return {}


def contar(domtbl, dominios):
    """(genome, domain) -> number of distinct proteins."""
    if not os.path.exists(domtbl):
        falha(f"{domtbl} does not exist; run script 39")
    vis = defaultdict(set)
    for linha in open(domtbl, errors="replace"):
        if linha.startswith("#"):
            continue
        p = linha.split()
        if len(p) < 4:
            continue
        alvo, dom = p[0], p[3]
        if dom not in dominios:
            continue
        vis[(canon(alvo.split("|", 1)[0]), dom)].add(alvo)
    return {k: len(v) for k, v in vis.items()}


def main():
    cur = f"{SAIDA}/curados.tsv"
    if not os.path.exists(cur):
        falha(f"{cur} does not exist; run script 40 first")
    grupo_de, desc = {}, {}
    for linha in open(cur, errors="replace"):
        if linha.startswith("dominio\t"):
            continue
        p = linha.rstrip("\n").split("\t")
        if len(p) < 2:
            continue
        grupo_de[p[0]] = p[1]
        desc[p[0]] = p[2] if len(p) > 2 else ""

    # clades
    censo = f"{BASE}/02_habitat/censo_por_genoma.tsv"
    if not os.path.exists(censo):
        falha(f"{censo} does not exist")
    clado = {}
    with open(censo, errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        ia, ic = cab.index("accession"), cab.index("genero")
        for linha in fh:
            p = linha.rstrip("\n").split("\t")
            if len(p) > max(ia, ic):
                g = p[ic].strip().replace("g__", "")
                if g in ORDEM:
                    clado[canon(p[ia].strip())] = g

    genomas = {c: [] for c in ORDEM}
    for cam in glob.glob(f"{FAA}/*.faa"):
        a = canon(os.path.basename(cam))
        if a in clado:
            genomas[clado[a]].append(a)
    print("genomes per clade: " + "  ".join(f"{c}={len(genomas[c])}" for c in ORDEM))
    if sum(len(v) for v in genomas.values()) < 200:
        falha("fewer than 200 genomes matched; check the census")

    ext = [canon(os.path.basename(c)) for c in glob.glob(f"{EXTFAA}/*.faa")]
    print(f"outgroup genomes: {len(ext)}")
    hab = achar_habitat()

    fam = contar(f"{TMP}/familia.domtbl", grupo_de)
    exr = contar(f"{TMP}/externos.domtbl", grupo_de)

    def media(dom, accs, tabela):
        if not accs:
            return float("nan")
        return sum(tabela.get((a, dom), 0) for a in accs) / len(accs)

    # ---------------- groups broken down
    for grupo in ("ancoragem de superficie", "pili e fimbrias"):
        doms = sorted(d for d, g in grupo_de.items() if g == grupo)
        linhas = []
        for d in doms:
            med = {c: media(d, genomas[c], fam) for c in ORDEM}
            e = media(d, ext, exr)
            if max([v for v in med.values() if v == v] + [0]) < 0.05 and (e != e or e < 0.05):
                continue
            linhas.append((sum(med.values()), d, med, e))
        linhas.sort(reverse=True)
        print(f"\n=== {grupo}: {len(linhas)} domains present of {len(doms)} ===")
        print(f"{'domain':<22}" + "".join(f"{c[:10]:>11}" for c in ORDEM)
              + f"{'outgroup':>11}   description")
        for _, d, med, e in linhas:
            print(f"{d[:21]:<22}" + "".join(f"{med[c]:>11.2f}" for c in ORDEM)
                  + f"{e:>11.2f}   {desc.get(d,'')[:46]}")
        tot = {c: sum(l[2][c] for l in linhas) for c in ORDEM}
        te = sum(l[3] for l in linhas if l[3] == l[3])
        print(f"{'TOTAL':<22}" + "".join(f"{tot[c]:>11.2f}" for c in ORDEM) + f"{te:>11.2f}")

    # ---------------- mucin, family against outgroups by habitat
    print("\n=== host-glycan binding ===")
    presentes = [d for d in MUCINA if d in grupo_de]
    fora = [d for d in MUCINA if d not in grupo_de]
    if fora:
        print(f"  absent from the curated list (never selected, or vetoed): {', '.join(fora)}")
    if not presentes:
        print("  none of the mucin domains is in the curated list")
    else:
        grupos_ext = defaultdict(list)
        for a in ext:
            grupos_ext[hab.get(a, "no code")].append(a)
        chaves = sorted(grupos_ext, key=lambda k: -len(grupos_ext[k]))
        print(f"{'domain':<22}" + "".join(f"{c[:10]:>11}" for c in ORDEM)
              + "".join(f"{k[:9]+'('+str(len(grupos_ext[k]))+')':>13}" for k in chaves))
        for d in presentes:
            linha = f"{d[:21]:<22}"
            for c in ORDEM:
                linha += f"{media(d, genomas[c], fam):>11.2f}"
            for k in chaves:
                linha += f"{media(d, grupos_ext[k], exr):>13.2f}"
            print(linha)
        print("\n  Reading: if a mucin domain gives zero in the family and a positive "
              "value\n  in the gut outgroups, the absence is functional. If it gives zero "
              "in both,\n  the absence is taxonomic and says nothing about function.")

    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
