#!/usr/bin/env python3
"""
Adherence machinery: pili, adhesins, surface anchoring, EPS and
carbohydrate-binding modules, across the 228 high-quality genomes of the
family and the 77 outgroup genomes.

PREDICTIONS STATED BEFORE RUNNING
  Niche conservation  -> equivalent repertoire between gut and aquatic clades;
                         nothing survives Benjamini-Hochberg.
  Adaptation at entry -> gut clades enriched in mucus binding, lectin and
                         immunoglobulin-like domains; aquatic clades enriched
                         in carbohydrate-binding modules (CBM).

Domains chosen by keyword over the NAME/DESC headers of Pfam-A.hmm, not by
accession typed from memory -- typing an accession from memory is what broke
script 30.

Normalisation: copies per Mb AND per thousand proteins, because the gut clades
have fewer proteins and the raw count would favour the aquatic ones on its own.
Control: ribosomal domains, which should stay flat.
"""
import os, sys, glob, re, subprocess, math
from collections import defaultdict

BASE   = os.path.expanduser("~/uba953")
SAIDA  = f"{BASE}/15_aderencia"
TMP    = "/var/tmp/uba953_anot/ader"
PFAM   = os.path.expanduser("~/db/pfam/Pfam-A.hmm")
THREADS = max(1, (os.cpu_count() or 2) - 2)

GUT  = {"Spyradosoma", "CALNBE01", "CAMFKE01"}
AQUA = {"UBA953", "UBA8828"}
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]

# ---------------------------------------------------------------- groups
# (label, patterns that NAME or DESC must contain)  -- lower case
GRUPOS = [
    ("pili e fimbrias", [
        r"\bpil[a-z]?\b", r"pilus", r"pilin", r"fimbri", r"\bflp\b", r"\btad[a-z]?\b",
        r"competence protein", r"prepilin", r"secretin", r"usher",
    ]),
    ("adesinas e lectinas", [
        r"adhesi", r"adhere", r"haemagglutinin", r"hemagglutinin", r"lectin",
        r"mucin", r"mucbp", r"\bmub\b", r"invasin", r"intimin",
        r"bacterial ig", r"big_", r"immunoglobulin-like", r"cadherin",
        r"fibronectin type iii", r"von willebrand factor type a", r"\bvwa\b",
        r"fg-gap", r"laminin g",
    ]),
    ("ancoragem de superficie", [
        r"s-layer", r"slh domain", r"surface layer", r"autotransporter",
        r"pep-cterm", r"exosortase", r"lpxtg", r"sortase", r"holdfast",
    ]),
    ("EPS e biofilme", [
        r"polysaccharide export", r"polysaccharide biosynthesis.*export",
        r"\bwza\b", r"\bwzy\b", r"\bwzx\b", r"\bpga[a-d]\b", r"poly-beta-1,6",
        r"biofilm", r"alginate", r"curli",
    ]),
    ("ligacao a carboidrato (CBM)", [
        r"carbohydrate.binding module", r"carbohydrate binding domain",
        r"cellulose.binding", r"chitin.binding", r"starch.binding",
        r"\bcbm_\b", r"\bcbm\d",
    ]),
    ("CONTROLE ribossomal", [
        r"ribosomal protein",
    ]),
]


def falha(msg):
    print(f"\n[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)


# ------------------------------------------------- locate the proteomes
def achar_proteomas():
    """Looks for the per-genome .faa files from script 16. Aborts rather than guess."""
    candidatos = [
        "/var/tmp/uba953_anot/faa",
        f"{BASE}/11_pangenoma/proteinas",
        f"{BASE}/11_pangenoma/faa",
        "/var/tmp/uba953_anot/proteinas",
    ]
    vistos = []
    for d in candidatos:
        n = len(glob.glob(f"{d}/*.faa"))
        vistos.append((d, n))
        if n >= 200:
            return d, n
    # broader sweep, only to report
    print("Could not find the proteome directory at the expected paths:")
    for d, n in vistos:
        print(f"  {n:>4} .faa em {d}")
    extra = []
    for raiz in (BASE, "/var/tmp/uba953_anot"):
        for d, _, fs in os.walk(raiz):
            k = sum(1 for f in fs if f.endswith(".faa"))
            if k >= 50:
                extra.append((k, d))
    if extra:
        print("\nDirectories with many .faa found in the sweep:")
        for k, d in sorted(extra, reverse=True)[:10]:
            print(f"  {k:>5} .faa em {d}")
        print("\nEdit 'candidatos' in the script with the right path and run again.")
    falha("per-genome proteomes not located")


# ------------------------------------------------- select the domains
def selecionar():
    if not os.path.exists(PFAM):
        falha(f"Pfam-A.hmm not found at {PFAM}")
    nome = desc = None
    sel = defaultdict(list)          # group -> [(NAME, DESC)]
    pats = [(g, [re.compile(p) for p in ps]) for g, ps in GRUPOS]
    with open(PFAM) as fh:
        for linha in fh:
            if linha.startswith("NAME "):
                nome = linha[5:].strip()
            elif linha.startswith("DESC "):
                desc = linha[5:].strip()
            elif linha.startswith("CKSUM") and nome:
                alvo = f"{nome} {desc or ''}".lower()
                for g, ps in pats:
                    if any(p.search(alvo) for p in ps):
                        sel[g].append((nome, desc or ""))
                        break
                nome = desc = None
    return sel


# ------------------------------------------------- statistics without scipy
def mannwhitney(a, b):
    """Two-sided U with tie correction; returns (U, p)."""
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")
    todos = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    postos = [0.0] * len(todos)
    i = 0
    empates = []
    while i < len(todos):
        j = i
        while j + 1 < len(todos) and todos[j + 1][0] == todos[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            postos[k] = r
        if j > i:
            empates.append(j - i + 1)
        i = j + 1
    r1 = sum(postos[k] for k in range(len(todos)) if todos[k][1] == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u = min(u1, n1 * n2 - u1)
    mu = n1 * n2 / 2.0
    n = n1 + n2
    corr = sum(t ** 3 - t for t in empates)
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


# ------------------------------------------------- main
def main():
    os.makedirs(SAIDA, exist_ok=True)
    os.makedirs(TMP, exist_ok=True)

    prot_dir, n_prot = achar_proteomas()
    print(f"proteomes: {n_prot} files in {prot_dir}")

    sel = selecionar()
    total = sum(len(v) for v in sel.values())
    print(f"\n=== Pfam domains selected ({total}) ===")
    for g, _ in GRUPOS:
        itens = sel.get(g, [])
        print(f"  {g}: {len(itens)}")
        for nm, ds in itens[:8]:
            print(f"      {nm:<22} {ds[:60]}")
        if len(itens) > 8:
            print(f"      ... and {len(itens)-8}")
    if total == 0:
        falha("no domain selected; revise the keywords")

    nomes = sorted({nm for v in sel.values() for nm, _ in v})
    grupo_de = {nm: g for g, v in sel.items() for nm, _ in v}

    # subset of HMMs
    hmm = f"{TMP}/ader.hmm"
    if not os.path.exists(hmm) or os.path.getsize(hmm) == 0:
        with open(f"{TMP}/nomes.txt", "w") as fh:
            fh.write("\n".join(nomes) + "\n")
        print(f"\nextracting {len(nomes)} HMMs...")
        r = subprocess.run(["hmmfetch", "-f", "-o", hmm, PFAM, f"{TMP}/nomes.txt"],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(hmm):
            falha(f"hmmfetch failed: {r.stderr[-800:]}")
    print(f"HMMs in {hmm} ({os.path.getsize(hmm)/1e6:.1f} MB)")

    # concatenated proteome, header carrying the genome
    faa = f"{TMP}/familia.faa"
    if not os.path.exists(faa) or os.path.getsize(faa) == 0:
        print("concatenating proteomes...")
        n = 0
        with open(faa, "w") as out:
            for cam in sorted(glob.glob(f"{prot_dir}/*.faa")):
                g = os.path.basename(cam).rsplit(".faa", 1)[0]
                for linha in open(cam):
                    if linha.startswith(">"):
                        out.write(f">{g}|{linha[1:].split()[0]}\n")
                        n += 1
                    else:
                        out.write(linha)
        print(f"  {n} proteins")

    # proteome of the 77 outgroup genomes
    EXT_DIR = "/var/tmp/uba953_anot/ext_faa"
    faa_ext = f"{TMP}/externos.faa"
    if not os.path.exists(faa_ext) or os.path.getsize(faa_ext) == 0:
        n_ext = len(glob.glob(f"{EXT_DIR}/*.faa"))
        if n_ext < 50:
            falha(f"outgroup proteomes not found at {EXT_DIR} ({n_ext} arquivos)")
        print(f"concatenating {n_ext} outgroup proteomes...")
        n = 0
        with open(faa_ext, "w") as out:
            for cam in sorted(glob.glob(f"{EXT_DIR}/*.faa")):
                g = os.path.basename(cam).rsplit(".faa", 1)[0]
                for linha in open(cam):
                    if linha.startswith(">"):
                        out.write(f">{g}|{linha[1:].split()[0]}\n")
                        n += 1
                    else:
                        out.write(linha)
        print(f"  {n} outgroup proteins")

    for rot, entrada, dom in (("familia", faa, f"{TMP}/familia.domtbl"),
                              ("externos", faa_ext, f"{TMP}/externos.domtbl")):
        if os.path.exists(dom) and os.path.getsize(dom) > 0:
            print(f"{rot}: domtbl already exists ({os.path.getsize(dom)/1e6:.1f} MB)")
            continue
        print(f"hmmsearch on {rot} com {THREADS} threads (slow)...")
        r = subprocess.run(["hmmsearch", "--cut_ga", "--cpu", str(THREADS),
                            "--domtblout", dom, "-o", "/dev/null", hmm, entrada],
                           capture_output=True, text=True)
        if r.returncode != 0:
            falha(f"hmmsearch on {rot} failed: {r.stderr[-800:]}")
        print(f"  {rot}: domtbl ready ({os.path.getsize(dom)/1e6:.1f} MB)")
    dom = f"{TMP}/familia.domtbl"
    print("\n>>> ANNOTATION FINISHED -- the per-clade count comes in the next step <<<")
    print(f"domtbl family:   {TMP}/familia.domtbl")
    print(f"domtbl outgroup: {TMP}/externos.domtbl")
    print(f"groups: {len(GRUPOS)}, domains: {len(nomes)}")
    with open(f"{SAIDA}/dominios.tsv", "w") as fh:
        fh.write("dominio\tgrupo\n")
        for nm in nomes:
            fh.write(f"{nm}\t{grupo_de[nm]}\n")
    print(f"list saved to {SAIDA}/dominios.tsv")


if __name__ == "__main__":
    main()
