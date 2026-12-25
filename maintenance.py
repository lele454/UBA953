#!/usr/bin/env python3
"""
Are the ancestral biosynthetic pathways being maintained, or merely not yet
lost?  Three independent measurements over files the pipeline already has.

  1. COST      how many genes, and what fraction of the genome, the ancestral
               pathways occupy, per clade. In a small genome space is dear:
               the fraction says what retention costs in terms of space.

  2. DECAY     for each ABSENT step of an ancestral pathway, searches the
               intergenic regions for the remnant of the gene (six-frame
               translation + hmmsearch with the step's own KOfam profile). For
               each step PRESENT, compares the protein length against the
               median of the same KO across the set, flagging truncations.
               Remnant found = recent loss, still visible.
               No remnant and no truncation = pathway intact.

  3. CODONS    codon-usage bias of the genes of the ancestral pathways against
               the rest of the genome, measured by Wright's Nc and controlled
               for GC3s (Nc falls on its own as GC3s moves away from 0.5; what
               matters is the departure BELOW the expected neutral curve, which
               indicates selection for efficient translation, that is, high
               expression).

None of the three proves the Black Queen Hypothesis: fitness cost and leakage
of the product are not measurable from a genome. What they separate is active
maintenance from passive retention.

Usage:  python3 scripts/maintenance.py
        python3 scripts/maintenance.py --pula-decaimento   (skips the slow step)
"""
VERSAO = "2026-12-23a-en"

import os, re, sys, glob, math, csv, shutil, argparse, subprocess, collections

PROJ_PADRAO = os.path.expanduser("~/uba953")
TRAB_PADRAO = "/var/tmp/uba953_anot"
OUT_PADRAO  = os.path.join(PROJ_PADRAO, "20_figuras")
PROP = {"UBA953": "Iasonosoma", "UBA8828": "Tiphysoma", "CAMFKE01": "Sialidosoma",
        "CALNBE01": "Rhamnosisoma", "Spyradosoma": "Spyradosoma"}
GUT = ("Spyradosoma", "Rhamnosisoma", "Sialidosoma")
MIN_INTERGENICO = 60      # bp; below this no useful fragment fits
TRUNC = 0.70              # below 70% of the KO median = truncated


# -------------------------------------------------------------------- helpers
def _raizes(base):
    vistos, out = set(), []
    for b in (base if isinstance(base, (list, tuple)) else [base]):
        if not b or not os.path.isdir(b):
            continue
        r = os.path.realpath(b)
        if r in vistos:
            continue
        vistos.add(r)
        out.append(b)
    return out


def acha(base, nome, obrigatorio=True):
    for b in _raizes(base):
        c = sorted(glob.glob(os.path.join(b, "**", nome), recursive=True))
        if c:
            return c[0]
    if obrigatorio:
        onde = ", ".join(_raizes(base)) or "(no valid directory)"
        sys.exit(f"ERROR: could not find {nome} under {onde}\n"
                 f"       use --proj and --trab to point at the right directories "
                 f"(kofam.tbl and faa/ live in the working directory)")
    return None


def acha_dir(base, nome, obrigatorio=True):
    for b in _raizes(base):
        c = sorted(d for d in glob.glob(os.path.join(b, "**", nome), recursive=True)
                   if os.path.isdir(d))
        if c:
            return c[0]
    if obrigatorio:
        onde = ", ".join(_raizes(base)) or "(no valid directory)"
        sys.exit(f"ERROR: could not find the directory {nome}/ under {onde}\n"
                 f"       use --trab to point at the working directory")
    return None


def le_fasta(cam):
    nome, buf = None, []
    with open(cam) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if nome:
                    yield nome, "".join(buf)
                nome, buf = ln[1:].rstrip("\n"), []
            else:
                buf.append(ln.strip())
    if nome:
        yield nome, "".join(buf)


def cds_do_faa(cam):
    """Prodigal puts the coordinates in the .faa header itself:
    '>contig_3 # 1203 # 2051 # 1 # ID=...'. Returns
    {id: (contig, start, end, strand, n_aa)}."""
    out = {}
    for cab, seq in le_fasta(cam):
        p = [x.strip() for x in cab.split("#")]
        if len(p) < 4:
            continue
        pid = p[0].split()[0]
        try:
            ini, fim, fita = int(p[1]), int(p[2]), int(p[3])
        except ValueError:
            continue
        contig = pid.rsplit("_", 1)[0]
        out[pid] = (contig, ini, fim, fita, len(seq.rstrip("*")))
    return out


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
CODONS = {}
BASES = "TCAG"
AAS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for i, b1 in enumerate(BASES):
    for j, b2 in enumerate(BASES):
        for k, b3 in enumerate(BASES):
            CODONS[b1 + b2 + b3] = AAS[i * 16 + j * 4 + k]


def revcomp(s):
    return s.translate(COMP)[::-1]


def traduz(s):
    return "".join(CODONS.get(s[i:i + 3].upper(), "X") for i in range(0, len(s) - 2, 3))


def seis_quadros(s):
    for q in range(3):
        yield traduz(s[q:])
    r = revcomp(s)
    for q in range(3):
        yield traduz(r[q:])


def nc_wright(seq):
    """Effective number of codons (Wright 1990) and GC3s of a CDS."""
    fam = collections.defaultdict(lambda: collections.Counter())
    gc3 = [0, 0]
    for i in range(0, len(seq) - 2, 3):
        cod = seq[i:i + 3].upper()
        aa = CODONS.get(cod)
        if aa is None or aa == "*":
            continue
        fam[aa][cod] += 1
        if cod[2] in "GC":
            gc3[0] += 1
        if cod[2] in "ATGC":
            gc3[1] += 1
    tam = {}
    for aa in fam:
        n = sum(1 for c in CODONS if CODONS[c] == aa)
        tam.setdefault(n, []).append(aa)
    F = {}
    for n, aas in tam.items():
        vals = []
        for aa in aas:
            tot = sum(fam[aa].values())
            if tot <= 1:
                continue
            s = sum((c / tot) ** 2 for c in fam[aa].values())
            f = (tot * s - 1) / (tot - 1)
            if f > 0:
                vals.append(f)
        if vals:
            F[n] = sum(vals) / len(vals)
    if 2 not in F or not F.get(2):
        return None, None
    nc = 2.0
    nc += 9 / F[2]
    nc += 1 / F[3] if F.get(3) else 3.0
    nc += 5 / F[4] if F.get(4) else 5.0
    nc += 3 / F[6] if F.get(6) else 3.0
    nc = min(nc, 61.0)
    g = gc3[0] / gc3[1] if gc3[1] else None
    return nc, g


def nc_esperado(g):
    """Wright's neutral curve: Nc expected from GC3s composition alone."""
    if g is None:
        return None
    return 2 + g + 29 / (g ** 2 + (1 - g) ** 2)


def mediana(v):
    v = sorted(v)
    n = len(v)
    return None if not n else (v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2)


def mw(a, b):
    if not a or not b:
        return None
    U = sum((x > y) + 0.5 * (x == y) for x in a for y in b)
    n1, n2 = len(a), len(b)
    sd = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    if not sd:
        return None
    z = (U - n1 * n2 / 2) / sd
    return z, math.erfc(abs(z) / math.sqrt(2))


# --------------------------------------------------------------------- inputs
def carrega(proj, trab):
    R = [trab, proj]
    cam_anc = acha(R, "ancestral_modulos.tsv")
    anc = [r for r in csv.DictReader(open(cam_anc, newline="", encoding="utf-8"),
                                     delimiter="\t")
           if r["limiar"] == "100" and r["mrca_enxertada"] == "presente"]
    if not anc:
        sys.exit("ERROR: ancestral_modulos.tsv has no ancestral modules at 100%. "
                 "Run ancestral.py first.")
    mods = {r["modulo"]: r["nome"] for r in anc}

    cam_mod = acha(R, "modulos.tsv")
    kos_mod = {}
    for ln in open(cam_mod):
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 4 and p[0] in mods:
            kos_mod[p[0]] = sorted(set(re.findall(r"K\d{5}", p[3])))
    faltam = [m for m in mods if m not in kos_mod]
    if faltam:
        sys.exit(f"ERROR: no KO definition for {faltam} in {cam_mod}")

    cam_tbl = acha(R, "kofam.tbl")
    ko_de = collections.defaultdict(dict)     # acc -> prot -> ko
    for ln in open(cam_tbl):
        if ln.startswith("#"):
            continue
        c = ln.split()
        if len(c) < 6:
            continue
        m = re.search(r"K\d{5}", c[2]) or re.search(r"K\d{5}", c[3])
        if not m:
            continue
        seq = c[0]
        if "|" not in seq:
            continue
        acc, prot = seq.split("|", 1)
        ko_de[acc][prot] = m.group(0)

    censo = {}
    with open(acha(R, "censo_por_genoma.tsv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            censo[re.sub(r"^(GB|RS)_", "", r["accession"])] = r

    d_faa = acha_dir(R, "faa")
    d_ext = acha_dir(R, "ext_faa", obrigatorio=False)
    # accession -> .fna map, scanning the project: .fna files live in several places
    fna = {}
    for b in _raizes(R):
        for cam in glob.glob(os.path.join(b, "**", "*.fna"), recursive=True):
            fna.setdefault(os.path.basename(cam)[:-4], cam)
    if not fna:
        sys.exit(f"ERROR: no .fna under {', '.join(_raizes(R))}")
    return mods, kos_mod, ko_de, censo, d_faa, d_ext, fna, cam_anc


def clado(acc, censo):
    """Accepts either the GTDB label or the proposed name, and never raises."""
    k = re.sub(r"^(GB|RS)_", "", acc)
    if k not in censo:
        return "outgroup"
    g = censo[k].get("genero", "")
    if g in PROP:
        return PROP[g]
    if g in PROP.values():
        return g
    return g or "undetermined"


# --------------------------------------------------------------------- 1. cost
def custo(accs, cds, ko_de, kos_alvo, censo, fna_tam):
    print("\n" + "=" * 72)
    print("1. COST: space the ancestral pathways occupy")
    print("=" * 72)
    linhas = []
    for a in accs:
        if a not in cds:
            continue
        alvo = [p for p, k in ko_de.get(a, {}).items() if k in kos_alvo and p in cds[a]]
        bp = sum(abs(cds[a][p][2] - cds[a][p][1]) + 1 for p in alvo)
        ncds = len(cds[a])
        tam = fna_tam.get(a)
        linhas.append({"accession": a, "clado": clado(a, censo), "genes": len(alvo),
                       "bp": bp, "cds_total": ncds, "genoma_bp": tam,
                       "pct_genes": 100 * len(alvo) / ncds if ncds else None,
                       "pct_bp": 100 * bp / tam if tam else None})
    porclado = collections.defaultdict(list)
    for r in linhas:
        porclado[r["clado"]].append(r)
    print(f"  {'clado':<14}{'n':>3}{'genes':>8}{'% of CDS':>11}{'% of genome':>13}"
          f"{'genome (Mb)':>13}")
    for cl in ("Spyradosoma", "Rhamnosisoma", "Sialidosoma", "Tiphysoma", "Iasonosoma",
               "outgroup"):
        rs = porclado.get(cl)
        if not rs:
            continue
        g = mediana([r["genes"] for r in rs])
        pg = mediana([r["pct_genes"] for r in rs if r["pct_genes"] is not None])
        pb = mediana([r["pct_bp"] for r in rs if r["pct_bp"] is not None])
        mb = mediana([r["genoma_bp"] for r in rs if r["genoma_bp"]])
        print(f"  {cl:<14}{len(rs):>3}{g:>8.0f}{pg:>11.2f}{pb:>13.2f}"
              f"{(mb / 1e6) if mb else 0:>13.2f}")
    gut = [r["pct_bp"] for r in linhas if r["clado"] in GUT and r["pct_bp"]]
    aqu = [r["pct_bp"] for r in linhas
           if r["clado"] in ("Tiphysoma", "Iasonosoma") and r["pct_bp"]]
    r_ = mw(gut, aqu)
    if r_:
        print(f"\n  % of genome, gut vs aquatic: "
              f"{mediana(gut):.2f} vs {mediana(aqu):.2f}   z={r_[0]:+.2f}  p={r_[1]:.3f}")
    return linhas


# -------------------------------------------------------------------- 2. decay
def decaimento(accs, cds, ko_de, kos_mod, mods, censo, fna_de, trab, proj):
    print("\n" + "=" * 72)
    print("2. DECAY: gene remnants in the absent steps, truncation in the present ones")
    print("=" * 72)
    hmmsearch = shutil.which("hmmsearch")
    perfis = acha([trab, proj], "kofam_sel.hmm", obrigatorio=False)
    if not hmmsearch or not perfis:
        print("  (skipped: need hmmsearch on PATH and kofam_sel.hmm)")
        return [], []

    # median length per KO, over all genomes
    comp_ko = collections.defaultdict(list)
    for a in accs:
        for p, k in ko_de.get(a, {}).items():
            if a in cds and p in cds[a]:
                comp_ko[k].append(cds[a][p][4])
    med_ko = {k: mediana(v) for k, v in comp_ko.items()}

    faltantes = collections.defaultdict(set)   # acc -> {absent ko}
    truncados, intactos = [], 0
    for a in accs:
        tem = {k for k in ko_de.get(a, {}).values()}
        for m, kos in kos_mod.items():
            for k in kos:
                if k in tem:
                    for p, kk in ko_de[a].items():
                        if kk == k and a in cds and p in cds[a]:
                            mk = med_ko.get(k)
                            if mk and cds[a][p][4] < TRUNC * mk:
                                truncados.append((a, clado(a, censo), m, k,
                                                  cds[a][p][4], mk))
                            else:
                                intactos += 1
                else:
                    faltantes[a].add(k)

    print(f"  steps present and of normal length      : {intactos}")
    print(f"  steps present but truncated (< {TRUNC:.0%} of the KO median): "
          f"{len(truncados)}")
    for a, cl, m, k, L, mk in sorted(truncados)[:15]:
        print(f"      {a:<18} {cl:<13} {m} {k}  {L} aa vs median {mk:.0f}")

    npassos = sum(len(v) for v in faltantes.values())
    print(f"\n  ABSENT steps to search for as remnants: {npassos} "
          f"in {len(faltantes)} genomes")
    if not npassos:
        return [], truncados

    achados = []
    tmp = os.path.join(trab if os.path.isdir(trab) else "/var/tmp",
                       "maintenance_tmp")
    os.makedirs(tmp, exist_ok=True)
    for n, (a, kos) in enumerate(sorted(faltantes.items()), 1):
        fna = fna_de.get(a)
        if not fna or a not in cds:
            continue
        # intergenic regions, from the CDS boundaries themselves
        porcontig = collections.defaultdict(list)
        for p, (c, i, f, s, L) in cds[a].items():
            porcontig[c].append((i, f))
        inter = []
        for cab, seq in le_fasta(fna):
            c = cab.split()[0]
            if c not in porcontig:
                continue
            ocup = sorted(porcontig[c])
            pos = 1
            for i, f in ocup:
                if i - pos >= MIN_INTERGENICO:
                    inter.append((f"{c}:{pos}-{i-1}", seq[pos - 1:i - 1]))
                pos = max(pos, f + 1)
            if len(seq) - pos >= MIN_INTERGENICO:
                inter.append((f"{c}:{pos}-{len(seq)}", seq[pos - 1:]))
        if not inter:
            continue
        faa_t = os.path.join(tmp, f"{a}.inter.faa")
        with open(faa_t, "w") as out:
            for nome_r, s in inter:
                for q, prot in enumerate(seis_quadros(s)):
                    for frag in prot.split("*"):
                        if len(frag) >= 20:
                            out.write(f">{nome_r}|q{q}\n{frag}\n")
        if os.path.getsize(faa_t) < 50:
            continue
        tbl = os.path.join(tmp, f"{a}.inter.tbl")
        subprocess.run([hmmsearch, "--tblout", tbl, "--cpu", "4", "-E", "1e-6",
                        perfis, faa_t], check=True, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        for ln in open(tbl):
            if ln.startswith("#"):
                continue
            c = ln.split()
            if len(c) < 5:
                continue
            m = re.search(r"K\d{5}", c[2]) or re.search(r"K\d{5}", c[3])
            if m and m.group(0) in kos:
                achados.append((a, clado(a, censo), m.group(0), c[0], float(c[4])))
        print(f"    [{n}/{len(faltantes)}] {a}: {len(kos)} absent steps, "
              f"{sum(1 for x in achados if x[0] == a)} remnants", flush=True)

    print(f"\n  REMNANTS FOUND: {len(achados)}")
    for a, cl, k, reg, ev in sorted(achados)[:20]:
        print(f"      {a:<18} {cl:<13} {k}  in {reg}  E={ev:.1e}")
    if not achados:
        print("      none. The absent steps left no detectable trace:")
        print("      ancient loss, or the step was never there.")
    return achados, truncados


# ------------------------------------------------------------------- 3. codons
def codons(accs, cds, ko_de, kos_alvo, censo, fna_de):
    print("\n" + "=" * 72)
    print("3. CODONS: bias of the ancestral pathways against the rest of the genome")
    print("=" * 72)
    print(f"  {'clado':<14}{'n':>3}{'dNc pathways':>11}{'dNc rest':>11}{'diff':>8}{'p':>9}")
    linhas = []
    for a in accs:
        fna = fna_de.get(a)
        if not fna or a not in cds:
            continue
        seqs = {cab.split()[0]: s for cab, s in le_fasta(fna)}
        alvo = {p for p, k in ko_de.get(a, {}).items() if k in kos_alvo}
        dv, dr = [], []
        for p, (c, i, f, fita, L) in cds[a].items():
            s = seqs.get(c)
            if not s or f > len(s) or (f - i + 1) < 300:
                continue
            sub = s[i - 1:f]
            if fita == -1:
                sub = revcomp(sub)
            nc, g = nc_wright(sub)
            if nc is None or g is None:
                continue
            esp = nc_esperado(g)
            d = nc - esp          # negative = more biased than neutral
            (dv if p in alvo else dr).append(d)
        if len(dv) < 5 or len(dr) < 50:
            continue
        r_ = mw(dv, dr)
        linhas.append({"accession": a, "clado": clado(a, censo), "n_vias": len(dv),
                       "dnc_vias": mediana(dv), "dnc_resto": mediana(dr),
                       "p": r_[1] if r_ else None})
    porclado = collections.defaultdict(list)
    for r in linhas:
        porclado[r["clado"]].append(r)
    for cl in ("Spyradosoma", "Rhamnosisoma", "Sialidosoma", "Tiphysoma", "Iasonosoma",
               "outgroup"):
        rs = porclado.get(cl)
        if not rs:
            continue
        mv = mediana([r["dnc_vias"] for r in rs])
        mr = mediana([r["dnc_resto"] for r in rs])
        nsig = sum(1 for r in rs if r["p"] is not None and r["p"] < 0.05
                   and r["dnc_vias"] < r["dnc_resto"])
        print(f"  {cl:<14}{len(rs):>3}{mv:>11.2f}{mr:>11.2f}{mv - mr:>8.2f}"
              f"   {nsig}/{len(rs)} genomes with greater bias in the pathways")
    print("\n  dNc = observed Nc minus the Nc expected from GC3s. More negative = more")
    print("  biased than composition alone would explain, which is associated with")
    print("  high expression. A negative 'diff' = pathways more biased than the rest.")
    return linhas


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proj", default=PROJ_PADRAO)
    ap.add_argument("--trab", default=None,
                    help=f"working directory holding faa/, gff/ and bio/ "
                         f"(default: {TRAB_PADRAO})")
    ap.add_argument("--out", default=OUT_PADRAO)
    ap.add_argument("--pula-decaimento", action="store_true")
    a = ap.parse_args()
    proj = os.path.expanduser(a.proj)
    if a.trab:
        trab = os.path.expanduser(a.trab)
    elif os.path.isdir(TRAB_PADRAO):
        trab = TRAB_PADRAO
    else:
        trab = proj
    out = os.path.expanduser(a.out)
    os.makedirs(out, exist_ok=True)
    print(f"maintenance {VERSAO}\n  project:   {proj}\n  working:   {trab}"
          + ("" if os.path.isdir(trab) else "   (DOES NOT EXIST)"))

    mods, kos_mod, ko_de, censo, d_faa, d_ext, fna_de, cam_anc = carrega(proj, trab)
    kos_alvo = {k for v in kos_mod.values() for k in v}
    print(f"  {len(mods)} ancestral modules, {len(kos_alvo)} KOs "
          f"(of {os.path.relpath(cam_anc, proj)})")

    cds, fna_tam = {}, {}
    for d in (d_faa, d_ext):
        if not d:
            continue
        for cam in sorted(glob.glob(os.path.join(d, "*.faa"))):
            acc = os.path.basename(cam)[:-4]
            if acc in ko_de:
                cds[acc] = cds_do_faa(cam)
    semfna = []
    for acc in cds:
        f = fna_de.get(acc)
        if f:
            fna_tam[acc] = sum(len(s) for _, s in le_fasta(f))
        else:
            semfna.append(acc)
    if semfna:
        print(f"  WARNING: {len(semfna)} genomes with no .fna located: {semfna[:4]}")
    accs = sorted(cds)
    print(f"  {len(accs)} genomes with proteome and annotation\n")
    if not accs:
        sys.exit("ERROR: no genome matched between faa/ and kofam.tbl")

    L1 = custo(accs, cds, ko_de, kos_alvo, censo, fna_tam)
    L2, L4 = ([], []) if a.pula_decaimento else decaimento(
        accs, cds, ko_de, kos_mod, mods, censo, fna_de, trab, proj)
    L3 = codons(accs, cds, ko_de, kos_alvo, censo, fna_de)

    c1 = os.path.join(out, "maintenance_custo.tsv")
    with open(c1, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(L1[0]), delimiter="\t")
        w.writeheader(); w.writerows(L1)
    c3 = os.path.join(out, "maintenance_codons.tsv")
    if L3:
        with open(c3, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(L3[0]), delimiter="\t")
            w.writeheader(); w.writerows(L3)
    c2 = os.path.join(out, "maintenance_restos.tsv")
    with open(c2, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "clado", "KO_ausente", "regiao_intergenica", "evalue"])
        w.writerows(L2)
    c4 = os.path.join(out, "maintenance_truncados.tsv")
    with open(c4, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "clado", "modulo", "KO", "comprimento_aa",
                    "mediana_KO_aa", "fracao_da_mediana"])
        for a_, cl, m, k, L, mk in sorted(L4):
            w.writerow([a_, cl, m, k, L, f"{mk:.0f}", f"{L / mk:.3f}"])
    print(f"\n  written:\n    {c1}\n    {c2}\n    {c3}\n    {c4}")


if __name__ == "__main__":
    main()
