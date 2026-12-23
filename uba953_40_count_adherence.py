#!/usr/bin/env python3
"""
Counting of the adherence machinery from the domtbl files already generated.

Curation: the keyword selection of script 39 brought in 791 domains, a good
part of them irrelevant (vertebrate secretin receptor, actin-binding protein,
alginate lyase, eukaryotic ribosome) and, worse, hundreds of immunoglobulin-fold
domains classified as adhesins. An Ig fold is a fold, not a function. This
script filters before counting and prints what it discarded.

Primary count: the number of PROTEINS per genome that carry the domain, not the
number of hits -- a protein with five Ig domains in tandem is not five adhesins.
Normalisation: copies per thousand proteins, which controls gene content
directly. Control: bacterial ribosomal domains, which should stay flat.
"""
import os, sys, glob, re, math
from collections import defaultdict

BASE  = os.path.expanduser("~/uba953")
SAIDA = f"{BASE}/15_aderencia"
TMP   = "/var/tmp/uba953_anot/ader"
FAA   = "/var/tmp/uba953_anot/faa"

GUT   = {"Spyradosoma", "CALNBE01", "CAMFKE01"}
AQUA  = {"UBA953", "UBA8828"}
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]

# ----------------------------------------------------------- curation
# out in any group: eukaryote, organelle, catabolic enzyme
VETO = [
    r"\b40s\b", r"\b60s\b", r"\b30s\b.*eukary", r"mitochondri", r"mitorib",
    r"apicomplex", r"archaeal", r"chloroplast", r"plastid",
    r"adherens", r"actin-binding", r"ablim", r"abpf", r"sirt1",
    r"\blyase\b", r"o-acetyl transferase", r"exo-oligo",
    r"\b7tm", r"transmembrane receptor", r"g-protein coupled",
]
# the adhesin group only accepts an explicit word for adhesion function;
# a bare Ig fold stays out
ADESAO_OK = [
    r"adhesin", r"\badhesion\b", r"mucin", r"mucus", r"mucbp",
    r"haemagglutinin", r"hemagglutinin", r"invasin", r"intimin", r"lectin",
]
# specific markers, reported one by one
MARCADORES = ["Amuc_1100", "MucBP", "MUB", "Mucin", "Flp_Fap", "TadE", "TadZ",
              "PilZ", "Secretin", "Secretin_N", "N_methyl", "Pilin",
              "B-sand_Pilin", "HfaD", "PEP-CTERM", "Exosortase_EpsH"]


def canon(x):
    """Canonical accession: GCA/GCF with version where present, otherwise the name
    itself without the common file suffixes."""
    m = re.search(r"(GC[AF]_\d+\.\d+)", x)
    if m:
        return m.group(1)
    m = re.search(r"(GC[AF]_\d+)", x)
    if m:
        return m.group(1)
    y = x
    for suf in ("_genomic", "_protein", "_proteins", "_prodigal", ".faa", ".fna"):
        y = y.replace(suf, "")
    return y.strip()


def falha(msg):
    print(f"\n[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)


def mannwhitney(a, b):
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")
    todos = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    postos = [0.0] * len(todos)
    i = 0
    emp = []
    while i < len(todos):
        j = i
        while j + 1 < len(todos) and todos[j + 1][0] == todos[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            postos[k] = r
        if j > i:
            emp.append(j - i + 1)
        i = j + 1
    r1 = sum(postos[k] for k in range(len(todos)) if todos[k][1] == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u = min(u1, n1 * n2 - u1)
    mu = n1 * n2 / 2.0
    n = n1 + n2
    corr = sum(t ** 3 - t for t in emp)
    var = n1 * n2 / 12.0 * ((n + 1) - corr / (n * (n - 1))) if n > 1 else 0.0
    if var <= 0:
        return u, 1.0
    z = max(0.0, abs(u - mu) - 0.5) / math.sqrt(var)
    return u, min(1.0, math.erfc(z / math.sqrt(2)))


def bh(ps):
    val = [(p, i) for i, p in enumerate(ps) if p == p]
    q = [float("nan")] * len(ps)
    if not val:
        return q
    val.sort()
    m = len(val)
    menor = 1.0
    for r in range(m - 1, -1, -1):
        p, i = val[r]
        menor = min(menor, p * m / (r + 1))
        q[i] = menor
    return q


def achar_clados():
    """genome -> clade. Looks for a TSV that contains the clade names."""
    cands = sorted(set(glob.glob(f"{BASE}/**/*.tsv", recursive=True)))
    bons = []
    for c in cands:
        try:
            txt = open(c, errors="replace").read(400000)
        except OSError:
            continue
        if "Spyradosoma" in txt and "UBA953" in txt and txt.count("\n") > 100:
            bons.append(c)
    if not bons:
        print("Could not find a clade table. TSVs seen under ~/uba953:")
        for c in cands[:40]:
            print(f"  {c}")
        falha("genome -> clade mapping not located")
    for cam in bons:
        mapa = {}
        with open(cam, errors="replace") as fh:
            cab = fh.readline().rstrip("\n").split("\t")
            iacc = next((i for i, h in enumerate(cab)
                         if re.search(r"acc|genoma|genome|id", h, re.I)), 0)
            icl = next((i for i, h in enumerate(cab)
                        if re.search(r"clado|clade|genus|genero|familia", h, re.I)), None)
            print(f"  {os.path.basename(cam)} header: {cab}")
            print(f"  accession column: {cab[iacc]!r}; clade column: "
                  f"{cab[icl]!r}" if icl is not None else "  no clade column")
            for linha in fh:
                p = linha.rstrip("\n").split("\t")
                if len(p) <= max(iacc, icl or 0):
                    continue
                acc = canon(p[iacc].strip())
                cl = p[icl].strip() if icl is not None else ""
                cl = cl.replace("g__", "").strip()
                if cl in ORDEM and acc:
                    mapa[acc] = cl
        if len(mapa) >= 150:
            print(f"clades read from {cam}: {len(mapa)} genomes")
            return mapa
    print("TSVs with the right names, but none yielded >=150 genomes mapped:")
    for c in bons:
        print(f"  {c}")
    falha("could not build genome -> clade; tell me which file to use")


def main():
    if not os.path.exists(f"{SAIDA}/dominios.tsv"):
        falha(f"{SAIDA}/dominios.tsv does not exist; run script 39 first")

    grupo_de, descartado = {}, defaultdict(list)
    bruto = defaultdict(list)
    for linha in open(f"{SAIDA}/dominios.tsv"):
        if linha.startswith("dominio\t"):
            continue
        nm, g = linha.rstrip("\n").split("\t")[:2]
        bruto[g].append(nm)

    # DESC of each domain, for the curation
    PFAM = os.path.expanduser("~/db/pfam/Pfam-A.hmm")
    desc = {}
    if os.path.exists(PFAM):
        nome = None
        for linha in open(PFAM):
            if linha.startswith("NAME "):
                nome = linha[5:].strip()
            elif linha.startswith("DESC ") and nome:
                desc[nome] = linha[5:].strip()
                nome = None
    veto = [re.compile(p) for p in VETO]
    okad = [re.compile(p) for p in ADESAO_OK]

    for g, nomes in bruto.items():
        for nm in nomes:
            alvo = f"{nm} {desc.get(nm,'')}".lower()
            if any(p.search(alvo) for p in veto):
                descartado["eucarioto, organela ou enzima catabolica"].append(nm)
                continue
            if g.startswith("adesinas") and not any(p.search(alvo) for p in okad):
                descartado["Ig fold with no declared adhesion function"].append(nm)
                continue
            if g.startswith("CONTROLE") and "ribosomal protein" not in alvo:
                descartado["control outside a ribosomal protein"].append(nm)
                continue
            grupo_de[nm] = g

    print("=== curation ===")
    for motivo, nomes in descartado.items():
        print(f"  discarded for {motivo}: {len(nomes)}")
        print(f"      e.g.: {', '.join(nomes[:6])}")
    mantidos = defaultdict(int)
    for nm, g in grupo_de.items():
        mantidos[g] += 1
    print(f"\n  kept: {len(grupo_de)} of {sum(len(v) for v in bruto.values())}")
    for g, _ in sorted(mantidos.items()):
        print(f"      {g}: {mantidos[g]}")

    mapa = achar_clados()

    # proteins per genome
    nprot, bruto_para_canon = {}, {}
    for cam in glob.glob(f"{FAA}/*.faa"):
        g = os.path.basename(cam).rsplit(".faa", 1)[0]
        c = canon(g)
        bruto_para_canon[g] = c
        with open(cam, "rb") as fh:
            nprot[c] = sum(1 for l in fh if l.startswith(b">"))
    print(f"proteins counted in {len(nprot)} genomes")

    comum = set(mapa) & set(nprot)
    print(f"genomes shared between census and proteomes: {len(comum)}")
    if len(comum) < 150:
        print("\n  sample of census keys:")
        for k in sorted(mapa)[:10]:
            print(f"      {k!r} -> {mapa[k]}")
        print("  sample of proteome keys (file name -> canonical):")
        for k in sorted(bruto_para_canon)[:10]:
            print(f"      {k!r} -> {bruto_para_canon[k]!r}")
        falha("the keys do not match; send me those samples")

    # domtbl -> distinct proteins per (genome, domain)
    def ler(cam):
        vis = defaultdict(set)
        if not os.path.exists(cam):
            falha(f"{cam} does not exist; run script 39")
        for linha in open(cam, errors="replace"):
            if linha.startswith("#"):
                continue
            p = linha.split()
            if len(p) < 4:
                continue
            alvo, dom = p[0], p[3]
            if dom not in grupo_de:
                continue
            gen = canon(alvo.split("|", 1)[0])
            vis[(gen, dom)].add(alvo)
        return vis

    vis = ler(f"{TMP}/familia.domtbl")

    por_gen = defaultdict(lambda: defaultdict(int))   # genome -> group -> proteins
    por_gen_dom = defaultdict(lambda: defaultdict(int))
    for (gen, dom), prots in vis.items():
        por_gen[gen][grupo_de[dom]] += len(prots)
        por_gen_dom[gen][dom] += len(prots)

    grupos = sorted(mantidos)
    print("\n=== copies per thousand proteins, per clade ===")
    print(f"{'grupo':<32}" + "".join(f"{c[:11]:>12}" for c in ORDEM))
    dados = {g: defaultdict(list) for g in grupos}
    for gen, cl in mapa.items():
        if gen not in nprot or nprot[gen] == 0:
            continue
        for g in grupos:
            dados[g][cl].append(1000.0 * por_gen[gen].get(g, 0) / nprot[gen])
    for g in grupos:
        linha = f"{g[:31]:<32}"
        for c in ORDEM:
            v = dados[g][c]
            linha += f"{(sum(v)/len(v) if v else float('nan')):>12.2f}"
        print(linha)
    print("\n n per clade: " + "  ".join(
        f"{c}={len([1 for x,y in mapa.items() if y==c and x in nprot])}" for c in ORDEM))

    print("\n=== freshwater against host (Mann-Whitney per genome) ===")
    ps, rot = [], []
    for g in grupos:
        a = [v for c in AQUA for v in dados[g][c]]
        h = [v for c in GUT for v in dados[g][c]]
        _, p = mannwhitney(a, h)
        ps.append(p)
        rot.append((g, sum(a)/len(a) if a else float('nan'),
                    sum(h)/len(h) if h else float('nan'), len(a), len(h)))
    qs = bh(ps)
    print(f"{'grupo':<32}{'fresh':>9}{'host':>9}{'p':>10}{'q':>10}")
    for (g, ma, mh, na, nh), p, q in zip(rot, ps, qs):
        marca = "  <<<" if q == q and q < 0.05 else ""
        print(f"{g[:31]:<32}{ma:>9.2f}{mh:>9.2f}{p:>10.4f}{q:>10.4f}{marca}")
    print(f"  (n = {rot[0][3]} freshwater genomes, {rot[0][4]} host)")

    print("\n=== specific markers (proteins per genome, mean) ===")
    presentes = [m for m in MARCADORES if m in grupo_de]
    ausentes = [m for m in MARCADORES if m not in grupo_de]
    if ausentes:
        print(f"  outside the curated list: {', '.join(ausentes)}")
    if presentes:
        print(f"{'domain':<20}" + "".join(f"{c[:11]:>12}" for c in ORDEM))
        for m in presentes:
            linha = f"{m[:19]:<20}"
            for c in ORDEM:
                v = [por_gen_dom[gen].get(m, 0) for gen, cl in mapa.items()
                     if cl == c and gen in nprot]
                linha += f"{(sum(v)/len(v) if v else float('nan')):>12.2f}"
            print(linha)

    # outgroup genomes
    vis_e = ler(f"{TMP}/externos.domtbl")
    pg_e = defaultdict(lambda: defaultdict(int))
    for (gen, dom), prots in vis_e.items():
        pg_e[gen][grupo_de[dom]] += len(prots)
    npe = {}
    for cam in glob.glob("/var/tmp/uba953_anot/ext_faa/*.faa"):
        g = canon(os.path.basename(cam).rsplit(".faa", 1)[0])
        with open(cam, "rb") as fh:
            npe[g] = sum(1 for l in fh if l.startswith(b">"))
    print(f"\n=== 77 outgroup genomes, mean per thousand proteins ({len(npe)} genomes) ===")
    print(f"{'grupo':<32}{'outgroup':>12}{'familia':>12}")
    for g in grupos:
        e = [1000.0 * pg_e[gen].get(g, 0) / npe[gen] for gen in npe if npe[gen]]
        f_ = [v for c in ORDEM for v in dados[g][c]]
        print(f"{g[:31]:<32}{(sum(e)/len(e) if e else float('nan')):>12.2f}"
              f"{(sum(f_)/len(f_) if f_ else float('nan')):>12.2f}")

    os.makedirs(SAIDA, exist_ok=True)
    with open(f"{SAIDA}/curados.tsv", "w") as fh:
        fh.write("dominio\tgrupo\tdesc\n")
        for nm, g in sorted(grupo_de.items()):
            fh.write(f"{nm}\t{g}\t{desc.get(nm,'')}\n")
    print(f"\ncurated list in {SAIDA}/curados.tsv")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
