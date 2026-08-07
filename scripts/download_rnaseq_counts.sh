#!/usr/bin/env bash

set -euo pipefail

INPUT_FILE="$1"
OUTPUT_DIR="${2:-output}"
GLOBAL_CACHE="${3:-}" # Accept global cache as 3rd argument

mkdir -p "$OUTPUT_DIR"

if [[ ! -f "$INPUT_FILE" ]]; then
  echo "Error: Input file '$INPUT_FILE' not found."
  exit 1
fi

echo "Extracting GEO accessions..."

accessions=$(awk -F'[\t ]+' '
  BEGIN {IGNORECASE=1}
  NR==1 {
    for (i=1; i<=NF; i++) if ($i == "accession") col=i
  }
  NR>1 && col {
    if ($col ~ /^GSE[0-9]+$/) print $col
  }
' "$INPUT_FILE")

echo "Starting downloads..."

for acc in $accessions; do
  echo "Processing accession: $acc"

  GZ_FILENAME="${acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
  TSV_FILENAME="${acc}_raw_counts_GRCh38.p13_NCBI.tsv"

  LOCAL_GZ="${OUTPUT_DIR}/${GZ_FILENAME}"
  LOCAL_TSV="${OUTPUT_DIR}/${TSV_FILENAME}"

  # 1. Check local working directory (in case of task retries)
  if [[ -f "$LOCAL_GZ" ]] || [[ -f "$LOCAL_TSV" ]]; then
    echo "  -> Already exists locally, skipping"
    continue
  fi

  # 2. Check global cache
  if [[ -n "$GLOBAL_CACHE" ]]; then
    if [[ -f "${GLOBAL_CACHE}/${GZ_FILENAME}" ]]; then
      echo "  -> Found .gz in global cache, copying..."
      cp "${GLOBAL_CACHE}/${GZ_FILENAME}" "$LOCAL_GZ"
      continue
    elif [[ -f "${GLOBAL_CACHE}/${TSV_FILENAME}" ]]; then
      echo "  -> Found .tsv in global cache, copying..."
      cp "${GLOBAL_CACHE}/${TSV_FILENAME}" "$LOCAL_TSV"
      continue
    fi
  fi

  # 3. Download if not found in cache
  URL="https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=${acc}&format=file&file=${GZ_FILENAME}"

  # Existence check
  if wget --spider -q "$URL"; then
    echo "  -> Downloading"
    wget -q -O "$LOCAL_GZ" "$URL"
  else
    echo "  -> Skipping (not available)"
    continue
  fi

  # Validation
  if [[ ! -s "$LOCAL_GZ" ]]; then
    echo "  -> Empty file, removing"
    rm -f "$LOCAL_GZ"
    continue
  fi

done

echo "All downloads complete."
