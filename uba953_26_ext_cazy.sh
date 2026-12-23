#!/bin/bash
set -e
TRAB=/var/tmp/uba953_anot
ENV=/home/mestre-leandro/micromamba/envs/gtotree/bin
CAZY=$(ls /home/mestre-leandro/db/dbcan/dbCAN*.txt /home/mestre-leandro/db/dbcan/*.hmm 2>/dev/null | head -1)

if [ ! -s "$TRAB/ext_todos.faa" ]; then
  : > "$TRAB/ext_todos.faa"
  for f in "$TRAB"/ext_faa/*.faa; do
    acc=$(basename "$f" .faa)
    awk -v a="$acc" '/^>/{print ">" a "|" substr($1,2); next}{gsub(/\*/,""); print}' "$f" \
      >> "$TRAB/ext_todos.faa"
  done
fi
echo "$(grep -c '^>' "$TRAB/ext_todos.faa") proteinas de grupo externo"

if [ ! -s "$TRAB/bio/ext_cazy.domtbl" ]; then
  echo "rodando dbCAN nos 77 externos (1 a 2 h)..."
  "$ENV/hmmsearch" --domtblout "$TRAB/bio/ext_cazy.domtbl" --cpu 8 \
    -E 1e-15 "$CAZY" "$TRAB/ext_todos.faa" > /dev/null
fi
echo "pronto: $TRAB/bio/ext_cazy.domtbl"
