#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "$project_root/data/raw"
for item in GSM6304413_EB_D0 GSM6304414_iMK_D3 GSM6304415_iMK_D5 GSM6304416_iMK_D7; do
    accession="${item%%_*}"
    for suffix in matrix.mtx genes.tsv barcodes.tsv; do
        target="$project_root/data/raw/$item.$suffix"
        if [[ -e "$target" ]]; then
            echo "Already exists, preserving: $target"
            continue
        fi
        url="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6304nnn/$accession/suppl/$item.$suffix.gz"
        curl --fail --location --retry 3 --connect-timeout 20 --output "$target.gz.part" "$url"
        gzip -t "$target.gz.part"
        gzip -dc "$target.gz.part" > "$target.part"
        mv "$target.part" "$target"
        mv "$target.gz.part" "$target.gz"
    done
done
echo 'GEO D7 has a known malformed tail; the notebook validates its hash and excludes three incomplete cells.'
