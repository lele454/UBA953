#!/usr/bin/env python3
"""
Two checks on PEP-CTERM, before any claim about it enters the text.

(1) DISTRIBUTION per genome, not the mean. Opitutaceae bacterium TAV2 encodes 194
    PEP-CTERM proteins (Haft, Payne & Selengut 2011), so the mean of 3.52 across
    the 77 outgroups may be hiding a distribution running from zero to two
    hundred. A clade mean against an order mean says nothing on a distribution
    like that.

(2) The actual MOTIF of the sequences that hit. Verrucomicrobiota use the
    VPDSG-CTERM variant: DG1235 has an exosortase and no canonical PEP-CTERM
    target, but 20 VPDSG-CTERM genes. If the PEP_exosort_dom HMM does not catch
    the variant, we are undercounting, possibly unevenly between clades.
"""
import os, sys, glob, re
from collections import defaultdict, Counter

BASE   = os.path.expanduser("~/uba953")
SAIDA  = f"{BASE}/15_aderencia"
TMP    = "/var/tmp/uba953_anot/ader"
ORDEM  = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
ALVOS  = ["PEP_exosort_dom", "Exosortase_EpsH"]
JANELA = 6     # length of the motif read at the start of the envelope
CAUDA  = 38    # final residues shown as an example


def falha(msg):
    print(f"\n[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)


def canon(x):
    m = re.search(r"(GC[AF]_\d+\.\d+)", x) or re.search(r"(GC[AF]_\d+)", x)
    if m:
        return m.group(1)
    y = x
    for s in ("_genomic", "_protein", "_proteins", "_prodigal", ".faa", ".fna"):
        y = y.replace(s, "")
    return y.strip()


def ler_domtbl(cam):
    """Returns {(genome, domain): {target: env_from}} and the set of targets."""
    if not os.path.exists(cam):
        falha(f"{cam} does not exist; run script 39")
    hits = defaultdict(dict)
    for linha in open(cam, errors="replace"):
        if linha.startswith("#"):
            continue
        p = linha.split()
        if len(p) < 21:
            continue
        alvo, dom = p[0], p[3]
        if dom not in ALVOS:
            continue
        try:
            env_from = int(p[19])
        except ValueError:
            continue
        gen = canon(alvo.split("|", 1)[0])
        # keeps the leftmost envelope when the protein has several domains
        atual = hits[(gen, dom)].get(alvo)
        if atual is None or env_from < atual:
            hits[(gen, dom)][alvo] = env_from
    return hits


def carregar_seqs(fasta, nomes):
    """Reads only the sequences whose headers are in 'nomes'."""
    if not os.path.exists(fasta):
        falha(f"{fasta} does not exist; run script 39")
    seqs, atual, buf = {}, None, []
    with open(fasta, errors="replace") as fh:
        for linha in fh:
            if linha.startswith(">"):
                if atual is not None:
                    seqs[atual] = "".join(buf)
                nome = linha[1:].split()[0]
                atual = nome if nome in nomes else None
                buf = []
            elif atual is not None:
                buf.append(linha.strip())
    if atual is not None:
        seqs[atual] = "".join(buf)
    return seqs


def resumo(vals):
    v = sorted(vals)
    if not v:
        return "no data"
    n = len(v)
    q = lambda f: v[min(n - 1, int(f * (n - 1) + 0.5))]
    return (f"n={n}  min={v[0]}  q25={q(.25)}  median={q(.5)}  q75={q(.75)}  "
            f"max={v[-1]}  mean={sum(v)/n:.2f}")


def main():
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

    gen_fam = {c: [] for c in ORDEM}
    for cam in glob.glob("/var/tmp/uba953_anot/faa/*.faa"):
        a = canon(os.path.basename(cam))
        if a in clado:
            gen_fam[clado[a]].append(a)
    gen_ext = [canon(os.path.basename(c))
               for c in glob.glob("/var/tmp/uba953_anot/ext_faa/*.faa")]
    print("genomes per clade: " + "  ".join(f"{c}={len(gen_fam[c])}" for c in ORDEM))
    print(f"outgroup genomes: {len(gen_ext)}")

    hf = ler_domtbl(f"{TMP}/familia.domtbl")
    he = ler_domtbl(f"{TMP}/externos.domtbl")

    # ---------------- (1) distribution
    for dom in ALVOS:
        print(f"\n=== {dom}: distribution of PROTEINS per genome ===")
        for c in ORDEM:
            vals = [len(hf.get((g, dom), {})) for g in gen_fam[c]]
            print(f"  {c:<14} {resumo(vals)}")
        vals_e = [len(he.get((g, dom), {})) for g in gen_ext]
        print(f"  {'OUTGROUP':<14} {resumo(vals_e)}")
        top = sorted(((len(he.get((g, dom), {})), g) for g in gen_ext), reverse=True)[:12]
        print(f"  outgroups with most copies: "
              + ", ".join(f"{g}={k}" for k, g in top if k > 0))
        zeros = sum(1 for g in gen_ext if not he.get((g, dom)))
        print(f"  outgroups with zero: {zeros} de {len(gen_ext)}")

    # ---------------- (2) motif
    dom = "PEP_exosort_dom"
    nomes_f = {a for (g, d), v in hf.items() if d == dom for a in v}
    nomes_e = {a for (g, d), v in he.items() if d == dom for a in v}
    print(f"\nloading {len(nomes_f)} family sequences and {len(nomes_e)} outgroup...")
    sf = carregar_seqs(f"{TMP}/familia.faa", nomes_f)
    se = carregar_seqs(f"{TMP}/externos.faa", nomes_e)

    def motivos(hits, seqs, genomas):
        cont, exemplos = Counter(), []
        for g in genomas:
            for alvo, env in hits.get((g, dom), {}).items():
                s = seqs.get(alvo)
                if not s:
                    continue
                m = s[env - 1: env - 1 + JANELA].upper()
                if m:
                    cont[m] += 1
                if len(exemplos) < 8:
                    exemplos.append((alvo.split("|")[-1], m, s[-CAUDA:]))
        return cont, exemplos

    print(f"\n=== motif in the first {JANELA} residues of the envelope of {dom} ===")
    todos = {}
    for c in ORDEM:
        cont, ex = motivos(hf, sf, gen_fam[c])
        todos[c] = cont
        tot = sum(cont.values())
        print(f"\n  {c}  ({tot} hits)")
        for m, k in cont.most_common(6):
            print(f"      {m:<10} {k:>5}  ({100*k/tot:>4.1f}%)" if tot else "")
        if ex:
            print(f"      example C-terminal tail: {ex[0][2]}")
    cont_e, ex_e = motivos(he, se, gen_ext)
    tot_e = sum(cont_e.values())
    print(f"\n  OUTGROUP  ({tot_e} hits)")
    for m, k in cont_e.most_common(8):
        print(f"      {m:<10} {k:>5}  ({100*k/tot_e:>4.1f}%)")
    if ex_e:
        print(f"      example C-terminal tail: {ex_e[0][2]}")

    print("\n=== how much starts with PEP, with VPDSG, or with something else ===")
    def classe(m):
        if m.startswith("PEP"):
            return "PEP"
        if m.startswith("VPDSG"):
            return "VPDSG"
        if m.startswith("VP"):
            return "VP* (outra variante)"
        return "outro"
    print(f"{'set':<16}{'PEP':>8}{'VPDSG':>8}{'VP*':>8}{'outro':>8}   n")
    for rot, cont in list(todos.items()) + [("OUTGROUP", cont_e)]:
        cl = Counter()
        for m, k in cont.items():
            cl[classe(m)] += k
        n = sum(cl.values())
        if not n:
            print(f"{rot[:15]:<16}" + "       -" * 4 + "   0")
            continue
        print(f"{rot[:15]:<16}"
              + f"{100*cl['PEP']/n:>7.1f}%"
              + f"{100*cl['VPDSG']/n:>7.1f}%"
              + f"{100*cl['VP* (outra variante)']/n:>7.1f}%"
              + f"{100*cl['outro']/n:>7.1f}%   {n}")
    print("\n  Reading: if 'other' dominates, the HMM envelope does not start at the\n"
          "  motif and this window measures something else. If VPDSG and VP* appear,\n"
          "  the HMM does catch the variant and the count is not blind to it.")

    os.makedirs(SAIDA, exist_ok=True)
    with open(f"{SAIDA}/pepcterm_caudas.txt", "w") as fh:
        for c in ORDEM:
            _, ex = motivos(hf, sf, gen_fam[c])
            fh.write(f"### {c}\n")
            for nome, m, cauda in ex:
                fh.write(f"{nome}\tmotif={m}\ttail={cauda}\n")
        fh.write("### OUTGROUP\n")
        for nome, m, cauda in ex_e:
            fh.write(f"{nome}\tmotif={m}\ttail={cauda}\n")
    print(f"\nexample tails in {SAIDA}/pepcterm_caudas.txt")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
