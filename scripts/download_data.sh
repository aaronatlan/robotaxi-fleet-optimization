#!/usr/bin/env bash
# Downloads the raw data into data/raw/ (not versioned).
# Usage: bash scripts/download_data.sh [MONTH ...]   e.g. bash scripts/download_data.sh 2025-09 2025-10
# Default month: 2025-09 (the month used for all results in this repo).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
RAW="$ROOT/data/raw"
mkdir -p "$RAW/tlc" "$RAW/nyiso"

MONTHS=("${@:-2025-09}")
TLC="https://d37ci6vzurychx.cloudfront.net"

fetch() {  # fetch URL DEST: skips files that are already there
  if [[ -s "$2" ]]; then echo "already there: $2"; else echo "downloading: $1"; curl -fL --retry 3 -o "$2" "$1"; fi
}

# TLC zones (lookup table + shapefile)
fetch "$TLC/misc/taxi_zone_lookup.csv" "$RAW/tlc/taxi_zone_lookup.csv"
fetch "$TLC/misc/taxi_zones.zip"       "$RAW/tlc/taxi_zones.zip"

for m in "${MONTHS[@]}"; do
  # Uber/Lyft trips (HVFHV), ~500 MB per month
  fetch "$TLC/trip-data/fhvhv_tripdata_${m}.parquet" "$RAW/tlc/fhvhv_tripdata_${m}.parquet"
  # NYISO day-ahead prices by zone (monthly archive of daily CSVs)
  ym="${m/-/}"
  fetch "http://mis.nyiso.com/public/csv/damlbmp/${ym}01damlbmp_zone_csv.zip" "$RAW/nyiso/${ym}_damlbmp_zone.zip"
done

echo "OK. Files in $RAW"
