#!/usr/bin/env python3
"""
Reconstruction of the ancestral metabolic content of the family UBA953.

Question: which KEGG modules were complete at the MRCA of the family, and what
did each genus do with them afterwards?

Three procedures, deliberately independent:

  A) COLLAPSED -- each genus becomes a single terminal (present if at least
     half of its genomes carry the module complete), over the fixed ladder
     (EXT,(Spyradosoma,(Rhamnosisoma,(Sialidosoma,(Tiphysoma,Iasonosoma))))).
     Fast, but it throws away within-genus variation -- and Sialidosoma has
     only one genome.

  B) REAL TREE -- the genome tree pruned to the annotated genomes present in
     it, nothing collapsed, each genome a tip with its own state. Preserves
     the topology, but loses the annotated genomes that never entered the tree
     (they were not representatives).

  C) GRAFTED TREE -- as B, plus the annotated genomes absent from the tree,
     each hung as a child of the node of its own genus. Uses ALL annotated
     genomes AND the topology, so it dominates A and B; the graft assumes only
     that a genome belongs to its genus, which is what the census states.
     This is the reference procedure, and the one adopted.

In all three, FULL Fitch parsimony: downpass (preliminary sets) and uppass
(final sets). The uppass matters: without it the outgroup does not help
resolve the ambiguous nodes, and the count of "present" comes out understated.

Where A and B agree, the collapse was not distorting. Where they diverge,
believe C.

Usage:  python3 scripts/ancestral.py
"""
VERSAO = "2026-12-23a-en"

import os, re, csv, sys, glob, argparse, collections

BASE_PADRAO = os.path.expanduser("~/uba953")
OUT_PADRAO  = os.path.join(BASE_PADRAO, "20_figuras", "ancestral_modulos.tsv")
LIMIARES = (100.0, 80.0)

PROP = {"UBA953": "Iasonosoma", "UBA8828": "Tiphysoma", "CAMFKE01": "Sialidosoma",
        "CALNBE01": "Rhamnosisoma", "Spyradosoma": "Spyradosoma"}
GEN  = ["Spyradosoma", "Rhamnosisoma", "Sialidosoma", "Tiphysoma", "Iasonosoma"]
ESCADA = ("EXT", ("Spyradosoma", ("Rhamnosisoma",
          ("Sialidosoma", ("Tiphysoma", "Iasonosoma")))))


def acha(base, nome):
    c = sorted(glob.glob(os.path.join(base, "**", nome), recursive=True))
    if not c:
        sys.exit(f"ERROR: could not find {nome} in {base}")
    return c[0]


# -------------------------------------------------------------- full Fitch
def fitch(no, est):
    """Returns {node_id: final_set}. 'no' is a tree of tuples/str,
    'est' maps leaf -> True/False/None (None = no data)."""
    baixo = {}

    def desce(n):
        if not isinstance(n, tuple):
            s = {est[n]} if est.get(n) is not None else {True, False}
            baixo[id(n) if not isinstance(n, str) else n] = s
            return s
        filhos = [desce(f) for f in n]
        inter = set.intersection(*filhos)
        s = inter if inter else set().union(*filhos)
        baixo[id(n)] = s
        return s

    desce(no)
    final = {}

    def sobe(n, pai_final):
        chave = id(n) if isinstance(n, tuple) else n
        s = baixo[chave]
        if pai_final is None:
            f = set(s)
        elif pai_final <= s:
            f = set(pai_final)
        else:
            filhos = [baixo[id(c) if isinstance(c, tuple) else c] for c in n] \
                     if isinstance(n, tuple) else []
            if filhos and set.intersection(*filhos):
                f = s | (pai_final & set().union(*filhos))
            else:
                f = s | pai_final
        final[chave] = f
        if isinstance(n, tuple):
            for c in n:
                sobe(c, f)

    sobe(no, None)
    return final


# ------------------------------------------------------------- reading
def carrega(base):
    comp = list(csv.DictReader(open(acha(base, "completude_por_genoma.tsv"),
                                    newline="", encoding="utf-8"), delimiter="\t"))
    censo = {}
    with open(acha(base, "censo_por_genoma.tsv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            censo[re.sub(r"^(GB|RS)_", "", r["accession"])] = r
    nome = {r["modulo"]: r["nome"] for r in comp}
    cat  = {r["modulo"]: r["categoria"] for r in comp}

    def grupo(a):
        k = re.sub(r"^(GB|RS)_", "", a)
        return PROP[censo[k]["genero"]] if k in censo else "EXT"

    return comp, censo, nome, cat, grupo


# -------------------------------------------------------- procedure A
def metodo_a(comp, grupo, limiar):
    por = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in comp:
        por[r["modulo"]][grupo(r["accession"])].append(float(r["completude"]) >= limiar)
    S, res = {}, {}
    for m in por:
        st = {g: (sum(por[m][g]) / len(por[m][g]) >= 0.5 if por[m].get(g) else None)
              for g in GEN + ["EXT"]}
        S[m] = st
        f = fitch(ESCADA, st)[id(ESCADA[1])]
        res[m] = "presente" if f == {True} else ("ausente" if f == {False} else "ambiguo")
    return S, res


# -------------------------------------------------------- procedure B
def le_newick(txt):
    s = txt.strip().rstrip(";")
    pos = [0]

    def no():
        if s[pos[0]] == "(":
            pos[0] += 1
            fs = []
            while True:
                fs.append(no())
                if s[pos[0]] == ",":
                    pos[0] += 1
                else:
                    break
            pos[0] += 1
            m = re.match(r"[^,\)\(:]*", s[pos[0]:]); pos[0] += m.end()
            if pos[0] < len(s) and s[pos[0]] == ":":
                pos[0] += re.match(r":[-\d.eE+]+", s[pos[0]:]).end()
            return tuple(fs)
        m = re.match(r"[^,\)\(:]+", s[pos[0]:]); pos[0] += m.end()
        rot = m.group(0)
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += re.match(r":[-\d.eE+]+", s[pos[0]:]).end()
        return rot
    return no()


def pontas(n):
    return [n] if isinstance(n, str) else [x for f in n for x in pontas(f)]


def poda(n, manter):
    """Keeps only the tips in 'manter'; collapses degree-1 nodes."""
    if isinstance(n, str):
        return n if n in manter else None
    fs = [x for x in (poda(f, manter) for f in n) if x is not None]
    if not fs:
        return None
    return fs[0] if len(fs) == 1 else tuple(fs)


def reenraiza(n, da_familia):
    """Rerooots on (family, outgroup). Returns (family_node, tree)."""
    fam, ext = [], []
    for t in pontas(n):
        (fam if t in da_familia else ext).append(t)
    if not fam or not ext:
        sys.exit("ERROR: cannot separate family from outgroup in the pruned tree")

    def acha_fam(x):
        if isinstance(x, str):
            return None
        ts = pontas(x)
        if all(t in da_familia for t in ts) and len(ts) == len(fam):
            return x
        for f in x:
            r = acha_fam(f)
            if r is not None:
                return r
        return None
    nf = acha_fam(n)
    if nf is None:
        sys.exit("ERROR: the family genomes do not form a clade in the pruned tree")
    resto = poda(n, set(ext))
    return nf, (nf, resto)


def escolhe_arvore(base, anot, censo, verboso=True):
    """Finds the genome tree that serves procedure B: the one holding both family
    AND outgroup genomes, covering the most annotated genomes. Does not rely on
    the file name, which varies."""
    cands = []
    for cam in sorted(set(glob.glob(os.path.join(base, "**", "*.treefile"), recursive=True))
                      | set(glob.glob(os.path.join(base, "**", "*.tree"), recursive=True))):
        try:
            txt = open(cam).read().strip()
            if not txt or txt.count("(") < 3:
                continue
            ts = set(pontas(le_newick(txt)))
        except Exception:
            continue
        if not any(t.startswith("GCA_") or t.startswith("GCF_") for t in ts):
            continue        # gene tree, not a genome tree
        fam = {t for t in ts if t in censo}
        ext = ts - fam
        cob = len(set(anot) & ts)
        if fam and ext and cob >= 5:
            cands.append((cob, len(ts), cam, len(fam), len(ext)))
    if not cands:
        return None
    cands.sort(reverse=True)
    cob, nt, cam, nf, ne = cands[0]
    if verboso:
        print(f"  tree chosen for procedure B: {os.path.relpath(cam, base)}")
        print(f"    {nt} tips ({nf} from the family, {ne} outgroup); "
              f"covers {cob} of {len(anot)} annotated genomes")
        if len(cands) > 1:
            print(f"    (another {len(cands)-1} candidates discarded for covering fewer)")
    return cam


def metodo_b(base, comp, censo, grupo, limiar, caminho=None, verboso=False):
    anot = sorted({re.sub(r"^(GB|RS)_", "", r["accession"]) for r in comp})
    cam = caminho or escolhe_arvore(base, anot, censo, verboso)
    if cam is None:
        return None, 0, 0
    arv = le_newick(open(cam).read())
    nas = [a for a in anot if a in set(pontas(arv))]
    pod = poda(arv, set(nas))
    da_fam = {a for a in nas if a in censo}
    nf, enr = reenraiza(pod, da_fam)
    por = collections.defaultdict(dict)
    for r in comp:
        k = re.sub(r"^(GB|RS)_", "", r["accession"])
        if k in set(nas):
            por[r["modulo"]][k] = float(r["completude"]) >= limiar
    res = {}
    for m in por:
        st = {t: por[m].get(t) for t in pontas(enr)}
        res[m] = fitch(enr, st)[id(nf)]
    rot = {m: ("presente" if f == {True} else ("ausente" if f == {False} else "ambiguo"))
           for m, f in res.items()}
    return rot, len(nas), len(da_fam)



def metodo_c(base, comp, censo, grupo, limiar, caminho=None):
    """As B, but grafts the annotated genomes absent from the tree at their genus node."""
    anot = sorted({re.sub(r"^(GB|RS)_", "", r["accession"]) for r in comp})
    cam = caminho or escolhe_arvore(base, anot, censo, verboso=False)
    if cam is None:
        return None, 0, 0
    arv = le_newick(open(cam).read())
    dentro = set(pontas(arv))
    nas = [a for a in anot if a in dentro]
    pod = poda(arv, set(nas))
    da_fam = {a for a in nas if a in censo}
    nf, enr = reenraiza(pod, da_fam)
    falt = [a for a in anot if a in censo and a not in dentro]
    porgen = collections.defaultdict(set)
    for a in da_fam:
        porgen[PROP[censo[a]["genero"]]].add(a)
    extras = collections.defaultdict(list)
    for a in falt:
        g = PROP[censo[a]["genero"]]
        if not porgen.get(g):
            continue          # whole genus absent from the tree: nothing to graft onto
        extras[g].append(a)
    nao_enxertados = [a for a in falt
                      if not porgen.get(PROP[censo[a]["genero"]])]

    def reconstroi(n):
        if isinstance(n, str):
            return n
        novo = tuple(reconstroi(f) for f in n)
        ts = set(pontas(n))
        for g, ex in extras.items():
            if ts == porgen[g]:
                return tuple(list(novo) + ex)
        return novo

    enrC = reconstroi(enr)
    fam_c = da_fam | {a for ex in extras.values() for a in ex}

    def acha_no(raiz):
        achado = [None]

        def anda(n):
            if isinstance(n, str):
                return
            if set(pontas(n)) == fam_c:
                achado[0] = n
            for f in n:
                anda(f)
        anda(raiz)
        return achado[0]
    nfC = acha_no(enrC)
    if nfC is None:
        return None, 0, 0
    por = collections.defaultdict(dict)
    todas = set(pontas(enrC))
    for r in comp:
        k = re.sub(r"^(GB|RS)_", "", r["accession"])
        if k in todas:
            por[r["modulo"]][k] = float(r["completude"]) >= limiar
    res = {}
    for m in por:
        st = {t: por[m].get(t) for t in pontas(enrC)}
        f = fitch(enrC, st)[id(nfC)]
        res[m] = "presente" if f == {True} else ("ausente" if f == {False} else "ambiguo")
    return res, len(todas), len(fam_c), sum(len(v) for v in extras.values()), nao_enxertados


# -------------------------------------------------------------- report
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=BASE_PADRAO)
    ap.add_argument("--out", default=OUT_PADRAO)
    ap.add_argument("--arvore", default=None,
                    help="path to the genome tree; by default it searches on its own")
    a = ap.parse_args()
    base = os.path.expanduser(a.base); out = os.path.expanduser(a.out)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    print(f"ancestral {VERSAO}\n  base: {base}")
    comp, censo, nome, cat, grupo = carrega(base)
    ng = len({r["accession"] for r in comp})
    print(f"  {ng} annotated genomes, {len({r['modulo'] for r in comp})} modules\n")

    anot = sorted({re.sub(r"^(GB|RS)_", "", r["accession"]) for r in comp})
    cam_arv = os.path.expanduser(a.arvore) if a.arvore else \
        escolhe_arvore(base, anot, censo, verboso=True)
    if cam_arv is None:
        print("  WARNING: no usable genome tree under the base directory.")
        print("         Running procedure A (collapsed) only. For procedure B, point")
        print("         to the tree with --arvore PATH.\n")
    else:
        print()

    linhas = []
    for limiar in LIMIARES:
        SA, rA = metodo_a(comp, grupo, limiar)
        rB, nB, nfam = metodo_b(base, comp, censo, grupo, limiar, caminho=cam_arv)
        if rB is None:
            rB = {}
        saida_c = metodo_c(base, comp, censo, grupo, limiar, caminho=cam_arv)
        if saida_c[0] is None:
            rC, nC, nfamC, nenx, naoenx = {}, 0, 0, 0, []
        else:
            rC, nC, nfamC, nenx, naoenx = saida_c
        cA = collections.Counter(rA.values()); cB = collections.Counter(rB.values())
        print(f"### module complete at >= {limiar:.0f}%")
        print(f"  A collapsed (6 terminals)             present {cA['presente']:>3}"
              f"   absent {cA['ausente']:>3}   ambiguous {cA['ambiguo']:>3}")
        if rB:
            print(f"  B pruned tree ({nB} tips, {nfam} from the family)  present"
                  f" {cB['presente']:>3}   absent {cB['ausente']:>3}"
                  f"   ambiguous {cB['ambiguo']:>3}")
        else:
            print("  B pruned tree                        (not run: no tree)")
        if rC:
            cC = collections.Counter(rC.values())
            print(f"  C grafted tree ({nC} tips, {nfamC} from the family, {nenx} grafted)"
                  f"  present {cC['presente']:>3}   absent {cC['ausente']:>3}"
                  f"   ambiguous {cC['ambiguo']:>3}   <<< reference")
            if naoenx:
                print(f"      not grafted (whole genus absent from the tree): {naoenx}")
        disc = sorted(m for m in rA if rB and rA[m] != rB.get(m))
        print(f"  disagreements A vs B: {len(disc)}"
              + ("".join(f"\n      {m} {nome[m][:46]}  A={rA[m]} B={rB.get(m)}"
                         for m in disc[:12]) if disc else ""))
        if limiar == 100.0:
            if rC:
                nucleo = sorted(m for m in rC if rC[m] == "presente")
                tres = sorted(m for m in nucleo
                              if rA.get(m) == "presente" and rB.get(m) == "presente")
                print(f"\n  MRCA by procedure C (reference): {len(nucleo)}"
                      f"   -- of which {len(tres)} also in A and B")
                for m in nucleo:
                    marca = "" if m in tres else "   (C and B only)" if rB.get(m) == "presente" \
                            else "   (C only)"
                    print(f"      {m}  {nome[m]}{marca}")
                frageis = sorted(m for m in rA
                                 if "presente" in (rA[m], rB.get(m), rC.get(m))
                                 and m not in nucleo)
                print(f"\n  present under some procedure but NOT under C: {len(frageis)}")
                for m in frageis:
                    print(f"      {m}  {nome[m][:44]:<44} "
                          f"A={rA[m]:<9} B={rB.get(m):<9} C={rC.get(m)}")
                pres = nucleo
            elif rB:
                nucleo = sorted(m for m in rA
                                if rA[m] == "presente" and rB.get(m) == "presente")
                print(f"\n  ROBUST CORE -- present under all procedures: {len(nucleo)}")
                for m in nucleo:
                    print(f"      {m}  {nome[m]}")
                frageis = sorted(m for m in rA
                                 if "presente" in (rA[m], rB.get(m)) and m not in nucleo)
                print(f"\n  under one procedure only (fragile): {len(frageis)}")
                for m in frageis:
                    print(f"      {m}  {nome[m][:48]:<48} "
                          f"col={rA[m]} tree={rB.get(m)}")
                pres = nucleo
            else:
                pres = sorted(m for m in rA if rA[m] == "presente")
            print(f"\n  modules reconstructed at the MRCA ({len(pres)}):")
            for c in ("aminoacido", "vitamina", "outro"):
                sel = [m for m in pres if cat[m] == c]
                if sel:
                    print(f"    [{c}]")
                    for m in sel:
                        print(f"      {m}  {nome[m]}")
            print(f"\n  retention of these {len(pres)} modules in each genus"
                  f" (presence now, all {sum(1 for a in {re.sub(r'^(GB|RS)_','',r['accession']) for r in comp} if a in censo)} family genomes):")
            print(f"    {'genero':<14}{'kept':>10}{'lost':>10}")
            for g in GEN:
                man = sum(1 for m in pres if SA[m][g] is True)
                print(f"    {g:<14}{man:>10}{len(pres)-man:>10}")
            ext = sum(1 for m in pres if SA[m]["EXT"] is True)
            print(f"    {'Opitutales ext.':<14}{ext:>10}{len(pres)-ext:>10}")
        print()
        for m in sorted(rA):
            linhas.append({"limiar": f"{limiar:.0f}", "modulo": m, "nome": nome[m],
                           "categoria": cat[m], "mrca_colapsado": rA[m],
                           "mrca_arvore_podada": rB.get(m, "na") if rB else "na",
                           "mrca_enxertada": rC.get(m, "na") if rC else "na",
                           **{g: ("1" if SA[m][g] else "0" if SA[m][g] is False else "")
                              for g in GEN + ["EXT"]}})
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0]), delimiter="\t")
        w.writeheader(); w.writerows(linhas)
    print(f"  written: {out}  ({len(linhas)} lines)")


if __name__ == "__main__":
    main()
