#!/usr/bin/env bash
# Move o projeto UBA953 para o HD externo e cria um atalho sem espacos no caminho.
set -uo pipefail

ORIG="/home/mestre-leandro/Área de trabalho/Dark matter/UBA953"
HD="/media/mestre-leandro/TOSHIBA EXT"
DEST="$HD/UBA953"
ATALHO="/home/mestre-leandro/uba953"

[ -d "$ORIG" ] || { echo "ERRO: nao achei $ORIG"; exit 1; }
[ -d "$HD" ]   || { echo "ERRO: HD externo nao montado em $HD"; exit 1; }

echo "=== tamanho por subpasta ==="
du -sh "$ORIG"/* 2>/dev/null | sort -h
echo "TOTAL: $(du -sh "$ORIG" | cut -f1)"
echo
echo "=== espaco ==="
echo -n "home:    "; df -h "$ORIG" | tail -1
echo -n "externo: "; df -h "$HD"   | tail -1
echo

PRECISA=$(du -sk "$ORIG" | cut -f1)
TEM=$(df -k "$HD" | tail -1 | awk '{print $4}')
if [ "$TEM" -lt "$((PRECISA + 1048576))" ]; then
  echo "ERRO: externo tem $((TEM/1024)) MB livres, precisa de $((PRECISA/1024)) MB + folga"
  exit 1
fi

echo "--- copiando (NTFS: sem permissoes/dono) ---"
mkdir -p "$DEST"
rsync -rt --info=progress2 --no-perms --no-owner --no-group \
      "$ORIG"/ "$DEST"/ || { echo "ERRO no rsync, nada foi apagado"; exit 1; }

N_ORIG=$(find "$ORIG" -type f | wc -l)
N_DEST=$(find "$DEST" -type f | wc -l)
echo
echo "arquivos origem: $N_ORIG   destino: $N_DEST"
if [ "$N_ORIG" -ne "$N_DEST" ]; then
  echo "ATENCAO: contagens diferentes. NAO apaguei a origem. Confira antes."
  exit 1
fi

rm -rf "$ORIG"
echo "origem removida"

[ -L "$ATALHO" ] && rm "$ATALHO"
ln -s "$DEST" "$ATALHO"
echo "atalho: $ATALHO -> $DEST"
echo
echo "=== espaco depois ==="
echo -n "home:    "; df -h /home | tail -1
echo -n "externo: "; df -h "$HD" | tail -1
echo
echo "A partir de agora os scripts usam $ATALHO como raiz do projeto."
echo
echo ">>> SCRIPT CONCLUIDO <<<"
