#!/usr/bin/env python3
"""Redoes alignment and tree for the glycan families, with the error left visible."""
import glob, os, subprocess, sys

MUC = "/var/tmp/uba953_anot/mucina"
SAIDA = "/home/mestre-leandro/uba953/14_mucinase"
ENV = "/home/mestre-leandro/micromamba/envs/gtotree/bin"
amb = dict(os.environ, PATH=f"{ENV}:{os.environ['PATH']}")

fasttree = next((f"{ENV}/{n}" for n in ("FastTree", "fasttree", "FastTreeMP")
                 if os.path.exists(f"{ENV}/{n}")), None)
if not fasttree:
    sys.exit("FastTree ausente")
print(f"fasttree: {fasttree}")

# works out the muscle syntax once
v = subprocess.run([f"{ENV}/muscle", "-version"], capture_output=True, text=True)
texto = (v.stdout + v.stderr).lower()
if not texto.strip():
    v = subprocess.run([f"{ENV}/muscle", "--version"], capture_output=True,
                       text=True)
    texto = (v.stdout + v.stderr).lower()
v5 = "muscle 5" in texto or "v5" in texto
print(f"muscle: {texto.strip().splitlines()[0] if texto.strip() else '?'} "
      f"-> sintaxe {'v5' if v5 else 'v3'}")


def conta(cam):
    return sum(1 for l in open(cam) if l.startswith(">")) if os.path.exists(cam) else 0


for fa in sorted(glob.glob(f"{MUC}/*.faa")):
    fam = os.path.basename(fa)[:-4]
    if fam in ("referencias", "consultas"):
        continue
    n = conta(fa)
    if n < 4:
        print(f"{fam}: {n} sequences, skipping")
        continue
    aln = f"{MUC}/{fam}.aln"
    if os.path.exists(aln):
        os.remove(aln)
    cmd = ([f"{ENV}/muscle", "-align", fa, "-output", aln] if v5
           else [f"{ENV}/muscle", "-in", fa, "-out", aln])
    print(f"\n{fam}: {n} sequences, aligning...", flush=True)
    r = subprocess.run(cmd, env=amb, capture_output=True, text=True)
    if conta(aln) < 4:
        alt = ([f"{ENV}/muscle", "-in", fa, "-out", aln] if v5
               else [f"{ENV}/muscle", "-align", fa, "-output", aln])
        print("  primeira sintaxe falhou, tentando a outra...")
        if os.path.exists(aln):
            os.remove(aln)
        r = subprocess.run(alt, env=amb, capture_output=True, text=True)
    if conta(aln) < 4:
        print(f"  ERROR in muscle: {(r.stderr or r.stdout).strip()[-300:]}")
        continue
    print(f"  alinhado: {conta(aln)} sequences")
    tre = f"{SAIDA}/{fam}.tree"
    with open(tre, "w") as o:
        rt = subprocess.run([fasttree, "-lg", aln], env=amb,
                            stdout=o, stderr=subprocess.PIPE, text=True)
    tam = os.path.getsize(tre)
    if tam < 50:
        print(f"  ERROR in FastTree: {rt.stderr.strip()[-300:]}")
    else:
        print(f"  tree: {tam} bytes -> {tre}")

print("\n>>> SCRIPT FINISHED <<<")
