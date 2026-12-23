#!/usr/bin/env python3
"""Check that the copies you actually ran match the ones in this repository.

Scripts were delivered loose into ~/Downloads and run from there, while the
repository was edited separately. If any pair diverged, the repository does not
reproduce the results in the manuscript. This compares them by content hash and
says which is which, without changing anything.

Usage:
    python3 verificar_manifesto.py                 # compares against ~/Downloads
    python3 verificar_manifesto.py OUTRA_PASTA
"""
import hashlib, os, pathlib, sys

RAIZ = pathlib.Path(__file__).resolve().parent
OUTRA = pathlib.Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 \
    else pathlib.Path("~/Downloads").expanduser()
MAN = RAIZ / "MANIFEST.sha256"

if not MAN.exists():
    sys.exit(f"[ERRO] {MAN} nao existe")
if not OUTRA.is_dir():
    sys.exit(f"[ERRO] {OUTRA} nao e uma pasta")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


esperado = {}
for ln in MAN.read_text(encoding="utf-8").splitlines():
    if ln.strip():
        h, caminho = ln.split("  ", 1)
        esperado[caminho] = h

print(f"repositorio : {RAIZ}")
print(f"comparando  : {OUTRA}\n")

iguais, difere, so_repo, intactos = [], [], [], []
for caminho, h in sorted(esperado.items()):
    no_repo = RAIZ / caminho
    if not no_repo.exists():
        print(f"[FALTA NO REPO] {caminho}")
        continue
    if sha(no_repo) != h:
        intactos.append(caminho)          # o manifesto ficou velho
    fora = OUTRA / pathlib.Path(caminho).name
    if not fora.exists():
        so_repo.append(caminho)
    elif sha(fora) == sha(no_repo):
        iguais.append(caminho)
    else:
        difere.append(caminho)

if intactos:
    print(f"!! {len(intactos)} arquivo(s) mudaram desde que o manifesto foi gerado:")
    for c in intactos:
        print(f"     {c}")
    print("   Regere o manifesto antes de confiar no resto.\n")

print(f"{len(iguais)} identico(s) nas duas pastas")
print(f"{len(so_repo)} so no repositorio (nunca foram copiados para {OUTRA.name})")

if difere:
    print(f"\n!! {len(difere)} arquivo(s) DIFEREM — o que voce rodou nao e o que esta no repositorio:")
    for c in difere:
        a, b = RAIZ / c, OUTRA / pathlib.Path(c).name
        print(f"     {c}")
        print(f"       repo  {sha(a)[:16]}  {a.stat().st_size:>7} bytes")
        print(f"       rodou {sha(b)[:16]}  {b.stat().st_size:>7} bytes")
    print("\n   Decida arquivo a arquivo qual versao vale, antes de publicar.")
else:
    print("\nNenhuma divergencia entre os que existem nas duas pastas.")
print("\n>>> SCRIPT FINISHED <<<")
