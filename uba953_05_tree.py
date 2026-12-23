#!/usr/bin/env python3
"""Phylogenomic tree of UBA953, working around GToTree's path-with-spaces bug.

Builds a space-free working directory on a filesystem with room, fills it with
symbolic links to the genomes (no disk cost), runs GToTree and IQ-TREE there, and
brings only the results back to the project folder.
"""
import csv, os, shutil, subprocess, sys

PROJ = "/home/mestre-leandro/Área de trabalho/Dark matter/UBA953"
FNA = os.path.join(PROJ, "03_genomes", "fna")
EST = os.path.join(PROJ, "04_estrutura")
OUT = os.path.join(PROJ, "05_filogenia")
EXT_FNA = os.path.join(OUT, "externos_fna")
THREADS = "4"
PRECISA_GB = 8


def livre_gb(p):
    try:
        s = os.statvfs(p)
        return s.f_bavail * s.f_frsize / 1e9
    except OSError:
        return -1.0


def escolher_workdir():
    cands = [os.environ.get("TMPDIR", ""), "/var/tmp", "/tmp",
             "/media/mestre-leandro/TOSHIBA EXT", "/mnt"]
    print("=== free space on the candidates ===")
    viaveis = []
    for c in cands:
        if not c or not os.path.isdir(c):
            continue
        g = livre_gb(c)
        print(f"  {g:7.1f} GB   {c}")
        if g >= PRECISA_GB:
            viaveis.append((g, c))
    if not viaveis:
        sys.exit(f"ERROR: no destination with {PRECISA_GB} GB free. "
                 "Free up space or connect the external drive.")
    # the one with most room, but with no spaces in the final path
    viaveis.sort(reverse=True)
    base = viaveis[0][1]
    wd = os.path.join(base, "uba953tree")
    if " " in wd:
        # path with a space (e.g. TOSHIBA EXT): makes a space-free shortcut in /tmp
        os.makedirs(wd, exist_ok=True)
        atalho = "/tmp/uba953tree"
        if os.path.islink(atalho) or os.path.exists(atalho):
            if os.path.islink(atalho):
                os.unlink(atalho)
        os.symlink(wd, atalho)
        print(f"\nthe real path has a space; using the shortcut {atalho} -> {wd}")
        wd = atalho
    os.makedirs(wd, exist_ok=True)
    return wd


def main():
    for p in ("GToTree", "iqtree3"):
        if subprocess.call(["which", p], stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL) != 0:
            sys.exit(f"ERROR: '{p}' is not on PATH. Activate the gtotree environment.")

    wd = escolher_workdir()
    print(f"\nworking directory: {wd}", flush=True)
    links = os.path.join(wd, "fna")
    os.makedirs(links, exist_ok=True)

    reps = []
    with open(os.path.join(EST, "clusters_especie.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            reps.append(r["representante"])

    n = 0
    for origem, nomes in ((FNA, [g + ".fna" for g in reps]),
                          (EXT_FNA, sorted(x for x in os.listdir(EXT_FNA)
                                           if x.endswith(".fna")))):
        for nome in nomes:
            alvo = os.path.join(links, nome)
            if not os.path.exists(alvo):
                os.symlink(os.path.join(origem, nome), alvo)
            n += 1
    lista = os.path.join(wd, "genomas.txt")
    with open(lista, "w", newline="\n") as fh:
        for f in sorted(os.listdir(links)):
            if f.endswith(".fna"):
                fh.write(os.path.join(links, f) + "\n")
    print(f"{n} genomes linked ({len(reps)} from the family + outgroups)", flush=True)

    dir_gt = os.path.join(wd, "gtotree")
    aln = None
    for cand in ("Aligned_SCGs_mod_names.faa", "Aligned_SCGs.faa"):
        if os.path.exists(os.path.join(dir_gt, cand)):
            aln = os.path.join(dir_gt, cand)
    if aln is None:
        print("\n--- GToTree ---", flush=True)
        env = dict(os.environ, TMPDIR=wd)
        r = subprocess.run(["GToTree", "-f", lista, "-H", "Bacteria",
                            "-j", THREADS, "-o", dir_gt, "-F"], env=env)
        for cand in ("Aligned_SCGs_mod_names.faa", "Aligned_SCGs.faa"):
            if os.path.exists(os.path.join(dir_gt, cand)):
                aln = os.path.join(dir_gt, cand)
        if aln is None:
            sys.exit(f"ERROR: GToTree exited (code {r.returncode}) without producing "
                     f"alignment in {dir_gt}. See the log in {dir_gt}/gtotree-runlog.txt")
    else:
        print(f"\n--- alignment already exists: {os.path.basename(aln)} ---", flush=True)

    ntax = sum(1 for ln in open(aln) if ln.startswith(">"))
    print(f"alignment with {ntax} taxa", flush=True)

    pref = os.path.join(wd, "uba953_scg")
    if not os.path.exists(pref + ".treefile"):
        print("\n--- IQ-TREE (ModelFinder + 1000 UFBoot) ---", flush=True)
        subprocess.run(["iqtree3", "-s", aln, "-m", "MFP", "-B", "1000",
                        "-alrt", "1000", "-T", THREADS, "--prefix", pref], check=True)

    print("\n--- bringing the results back to the project ---", flush=True)
    for suf in (".treefile", ".iqtree", ".log", ".contree"):
        if os.path.exists(pref + suf):
            shutil.copy2(pref + suf, os.path.join(OUT, "uba953_scg" + suf))
    shutil.copy2(aln, os.path.join(OUT, os.path.basename(aln)))
    print(f"tree: {os.path.join(OUT, 'uba953_scg.treefile')}")
    print(f"intermediates were left in {wd} (delete when finished)")
    print("\n>>> SCRIPT FINISHED <<<")


if __name__ == "__main__":
    main()
