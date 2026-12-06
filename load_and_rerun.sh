#!/usr/bin/env bash
# Load dataset into population_genomics and rerun Q1-Q5 into results_rerun/.
# Does not touch results/.
set -euo pipefail
cd "$(dirname "$0")"

OUT=results_rerun
mkdir -p "$OUT"
DB="${DB:-population_genomics}"
PSQL=(sudo -u postgres psql -v ON_ERROR_STOP=1 -d "$DB")

echo "==> Ensuring database exists"
sudo -u postgres psql -v ON_ERROR_STOP=1 -d postgres -tc \
  "SELECT 1 FROM pg_database WHERE datname = '${DB}'" | grep -q 1 \
  || sudo -u postgres createdb "$DB"

echo "==> Extension"
"${PSQL[@]}" -c "CREATE EXTENSION IF NOT EXISTS population_genomics;"

echo "==> Decompress raw_seq if needed"
if [ ! -f dataset/raw_seq.tsv ]; then
  gunzip -k dataset/raw_seq.tsv.gz
fi

echo "==> Load raw schema + CSV/TSV (from dataset/)"
(
  cd dataset
  sudo -u postgres psql -v ON_ERROR_STOP=1 -d "$DB" -f schema.sql -f load.sql
)

echo "==> Typed tables"
"${PSQL[@]}" -f dataset/tables.sql

echo "==> Populate typed tables (can take a while)"
"${PSQL[@]}" -f sql/populate_typed.sql

echo "==> Validate"
"${PSQL[@]}" -f sql/validate_dataset.sql | tee "$OUT/validate_dataset.txt"

echo "==> Queries Q1-Q5 -> $OUT/"
for q in 1 2 3 4 5; do
  "${PSQL[@]}" -f "queries/q${q}.sql" >"$OUT/q${q}_execution.txt" 2>&1
  echo "  wrote $OUT/q${q}_execution.txt"
done

echo "Done. Original results/ unchanged."
