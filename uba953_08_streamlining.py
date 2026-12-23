#!/usr/bin/env python3
"""Genome size, GC and coding density per clade and per habitat.

Tests the narrowing along the host -> freshwater ladder. Uses the clades confirmed
on the tree (all five GTDB genera came out monophyletic at 100/100, so the genus
serves as the clade label and covers all 441 genomes). Pulls GC, coding density and
protein counts from the GTDB metadata, recomputing nothing.

Usage: python3 scripts/uba953_08_streamlining.py [bac120_metadata.tsv.gz]
"""
import csv, gzip, os, sys
from collections import Counter, defaultdict

PROJ = "/home/mestre-leandro/uba953"
CENSO = os.path.join(PROJ, "02_habitat", "censo_por_genoma.tsv")
EST = os.path.join(PROJ, "04_estrutura")
OUT = os.path.join(PROJ, "06_estreitamento")
FIG = os.path.join(PROJ, "06_figuras")
for d in (OUT, FIG):
    os.makedirs(d, exist_ok=True)

TAXON = "f__UBA953"
# ladder order, from most basal to most derived (see the tree)
ORDEM = ["Spyradosoma", "CALNBE01", "CAMFKE01", "UBA8828", "UBA953"]
ROTULO = {"Spyradosoma": "Spyradosoma", "CALNBE01": "CALNBE01",
          "CAMFKE01": "CAMFKE01", "UBA8828": "UBA8828", "UBA953": "UBA953"}


def achar_metadata():
    if len(sys.argv) > 1 and os.path.exists(sys.argv[1]):
        return sys.argv[1]
    for raiz in [os.path.expanduser("~/Área de trabalho"), os.path.expanduser("~")]:
        for dirpath, _, nomes in os.walk(raiz):
            for n in nomes:
                if n.startswith("bac120_metadata") and n.endswith(".tsv.gz"):
                    return os.path.join(dirpath, n)
    sys.exit("ERROR: could not find bac120_metadata*.tsv.gz. Pass the path as an argument.")


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    # ---- which representatives went missing from the tree ----
    reps = {}
    with open(os.path.join(EST, "clusters_especie.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            reps[r["representante"]] = r["genero_gtdb"]
    nwk = open(os.path.join(PROJ, "05_filogenia", "uba953_scg.treefile")).read()
    sumiram = [g for g in reps if g not in nwk]
    print(f"=== REPRESENTATIVES ABSENT FROM THE TREE: {len(sumiram)} ===")
    for g in sumiram:
        print(f"  {g}  genus={reps[g] or '?'}")

    # ---- metadata ----
    hab = {}
    with open(CENSO, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            hab[r["accession"]] = r["habitat"]

    linhas = []
    cam = achar_metadata()
    print(f"\nreading {cam}", flush=True)
    with gzip.open(cam, "rt", encoding="utf-8", errors="replace") as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        i = {c: k for k, c in enumerate(cab)}
        def col(*c):
            for x in c:
                if x in i:
                    return i[x]
            return None
        iT, iA = i["gtdb_taxonomy"], i["accession"]
        iS, iG = col("genome_size"), col("gc_percentage", "gc_content")
        iD, iP = col("coding_density"), col("protein_count")
        iC = col("checkm2_completeness", "checkm_completeness")
        iX = col("checkm2_contamination", "checkm_contamination")
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if TAXON not in p[iT]:
                continue
            tax = dict(x.split("__", 1) for x in p[iT].split(";"))
            comp = f(p[iC]) if iC is not None else None
            tam = f(p[iS]) if iS is not None else None
            if not comp or not tam:
                continue
            linhas.append({
                "accession": p[iA], "clado": tax.get("g", "?"),
                "habitat": hab.get(p[iA], "?"),
                "tam_mb": tam / 1e6,
                "tam_est_mb": tam / 1e6 * 100.0 / comp,
                "gc": f(p[iG]) if iG is not None else None,
                "dens": f(p[iD]) if iD is not None else None,
                "prot": f(p[iP]) if iP is not None else None,
                "compl": comp, "cont": f(p[iX]) if iX is not None else None,
            })
    print(f"{len(linhas)} genomes with complete metadata")

    with open(os.path.join(OUT, "metricas_por_genoma.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(linhas)

    hq = [l for l in linhas if l["compl"] >= 90 and (l["cont"] or 0) <= 5]
    print(f"{len(hq)} high quality (used in the statistics)\n")

    def resumo(sub, campo):
        v = sorted(x[campo] for x in sub if x[campo] is not None)
        if not v:
            return None
        n = len(v)
        med = v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2
        m = sum(v) / n
        dp = (sum((x - m) ** 2 for x in v) / n) ** 0.5 if n > 1 else 0.0
        return n, m, dp, med, v[0], v[-1]

    print("=== PER CLADE (HQ), in ladder order ===")
    print(f"{'clado':<14}{'n':>4}{'size Mb':>10}{'est size':>10}{'GC%':>8}"
          f"{'dens%':>8}{'prot':>8}")
    for c in ORDEM:
        sub = [l for l in hq if l["clado"] == c]
        if not sub:
            continue
        r = {k: resumo(sub, k) for k in ("tam_mb", "tam_est_mb", "gc", "dens", "prot")}
        print(f"{ROTULO[c]:<14}{len(sub):>4}"
              f"{r['tam_mb'][1]:>10.2f}{r['tam_est_mb'][1]:>10.2f}"
              f"{(r['gc'][1] if r['gc'] else 0):>8.1f}"
              f"{(r['dens'][1] if r['dens'] else 0):>8.1f}"
              f"{(r['prot'][1] if r['prot'] else 0):>8.0f}")

    print("\n=== HABITAT x CLADE (HQ) ===")
    tab = defaultdict(Counter)
    for l in hq:
        tab[l["habitat"]][l["clado"]] += 1
    pres = [c for c in ORDEM if any(tab[h][c] for h in tab)]
    print(f"{'habitat':<22}" + "".join(f"{ROTULO[c][:12]:>14}" for c in pres))
    for h in sorted(tab, key=lambda x: -sum(tab[x].values())):
        print(f"{h:<22}" + "".join(f"{tab[h].get(c,0):>14}" for c in pres))

    # ---- statistics ----
    try:
        from scipy.stats import kruskal, mannwhitneyu
    except ImportError:
        print("\nWARNING: scipy missing; skipping the tests. "
              "Run in an environment with scipy to get the p-values.")
        kruskal = None
    if kruskal:
        print("\n=== TESTS (estimated size, HQ) ===")
        grupos = [[l["tam_est_mb"] for l in hq if l["clado"] == c] for c in ORDEM]
        grupos = [g for g in grupos if len(g) >= 3]
        if len(grupos) >= 2:
            H, p = kruskal(*grupos)
            print(f"Kruskal-Wallis: H={H:.2f}  p={p:.3g}")
        aqua = [l["tam_est_mb"] for l in hq if l["clado"] in ("UBA953", "UBA8828")]
        hosp = [l["tam_est_mb"] for l in hq if l["clado"] in ("Spyradosoma", "CALNBE01")]
        if len(aqua) >= 3 and len(hosp) >= 3:
            U, p = mannwhitneyu(aqua, hosp)
            ma, mh = sum(aqua) / len(aqua), sum(hosp) / len(hosp)
            print(f"freshwater (n={len(aqua)}, {ma:.2f} Mb) vs "
                  f"host/basal (n={len(hosp)}, {mh:.2f} Mb): "
                  f"U={U:.0f}  p={p:.3g}  difference={ma-mh:+.2f} Mb")

    # ---- figure ----
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nWARNING: matplotlib missing; figure not generated.")
        print("\n>>> SCRIPT FINISHED <<<")
        return

    campos = [("tam_est_mb", "Estimated genome size (Mb)"),
              ("gc", "GC content (%)"),
              ("dens", "Coding density (%)"),
              ("prot", "Predicted proteins")]
    clados = [c for c in ORDEM if len([l for l in hq if l["clado"] == c]) >= 2]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.4))
    import random
    random.seed(0)
    for k, (campo, rot) in enumerate(campos):
        ax = axes[k // 2][k % 2]
        dados = [[l[campo] for l in hq if l["clado"] == c and l[campo] is not None]
                 for c in clados]
        bp = ax.boxplot(dados, widths=0.55, showfliers=False, patch_artist=True)
        for caixa in bp["boxes"]:
            caixa.set(facecolor="#e8e8e8", edgecolor="#444444", linewidth=0.8)
        for parte in ("whiskers", "caps", "medians"):
            for art in bp[parte]:
                art.set(color="#444444", linewidth=0.8)
        for j, d in enumerate(dados, 1):
            ax.plot([j + random.uniform(-0.16, 0.16) for _ in d], d,
                    "o", ms=2.4, mfc="#2b6cb0", mec="none", alpha=0.55)
        ax.set_xticks(range(1, len(clados) + 1))
        ax.set_xticklabels([ROTULO[c] for c in clados], rotation=30,
                           ha="right", fontsize=8)
        ax.set_ylabel(rot, fontsize=9)
        ax.tick_params(labelsize=8)
        for lado in ("top", "right"):
            ax.spines[lado].set_visible(False)
        ax.text(-0.18, 1.04, f"{chr(97+k)})", transform=ax.transAxes,
                fontsize=11, fontweight="bold", va="bottom")
    fig.tight_layout()
    alvo = os.path.join(FIG, "fig_streamlining_by_clade.pdf")
    fig.savefig(alvo, format="pdf", bbox_inches="tight")
    print(f"\nfigure: {alvo}")
    print(f"table: {os.path.join(OUT, 'metricas_por_genoma.tsv')}")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
