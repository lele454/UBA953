#!/usr/bin/env bash
# Baixa os genomas de UBA953 ("Spyradosomataceae") a partir do censo do passo 1.
set -euo pipefail

PROJ="/home/mestre-leandro/Área de trabalho/Dark matter/UBA953"
CENSO="$PROJ/02_habitat/censo_por_genoma.tsv"
DEST="$PROJ/03_genomes"
mkdir -p "$DEST/fna"
cd "$DEST"

[ -f "$CENSO" ] || { echo "ERRO: nao achei $CENSO — rode o passo 1 antes."; exit 1; }
command -v datasets >/dev/null || { echo "ERRO: 'datasets' do NCBI nao esta no PATH."; exit 1; }

# coluna 1 = accession GTDB (GB_GCA_... / RS_GCF_...); remove o prefixo de 3 caracteres
awk -F'\t' 'NR>1 && $1!="" {print substr($1,4)}' "$CENSO" | sort -u > accessions.txt
N=$(wc -l < accessions.txt)
echo "accessions a baixar: $N"

echo "--- baixando (dehydrated) ---"
datasets download genome accession --inputfile accessions.txt \
  --dehydrated --include genome --filename uba953.zip

rm -rf ncbi_dataset README.md md5sum.txt 2>/dev/null || true
unzip -oq uba953.zip
echo "--- reidratando ---"
datasets rehydrate --directory . --max-workers 4

echo "--- juntando os .fna em $DEST/fna ---"
find ncbi_dataset/data -name '*_genomic.fna' | while read -r f; do
  acc=$(basename "$(dirname "$f")")
  cp -n "$f" "fna/${acc}.fna"
done

BAIXADOS=$(ls -1 fna/*.fna 2>/dev/null | wc -l)
echo
echo "esperados: $N   baixados: $BAIXADOS"
if [ "$BAIXADOS" -lt "$N" ]; then
  ls -1 fna/*.fna | sed 's|.*/||; s|\.fna$||' | sort > baixados.txt
  comm -23 accessions.txt baixados.txt > faltantes.txt
  echo "faltantes ($(wc -l < faltantes.txt)) listados em $DEST/faltantes.txt"
fi
du -sh fna

echo
echo ">>> SCRIPT CONCLUIDO <<<"
