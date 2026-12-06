#!/usr/bin/env bash
# Compile, install, and run tests + Q1-Q5 into results_rerun/
# without touching results/.
set -euo pipefail
cd "$(dirname "$0")"

OUT=results_rerun
mkdir -p "$OUT"

DB="${DB:-population_genomics}"

echo "==> Building"
make

echo "==> Installing extension"
sudo make install

PSQL=(sudo -u postgres psql -v ON_ERROR_STOP=1 -d "$DB")

echo "==> Writing outputs to $OUT/ (database=$DB)"

"${PSQL[@]}" -f tests/test_population_genomics.sql \
  >"$OUT/test_results.txt" 2>&1
echo "  wrote $OUT/test_results.txt"

for q in 1 2 3 4 5; do
  "${PSQL[@]}" -f "queries/q${q}.sql" \
    >"$OUT/q${q}_execution.txt" 2>&1
  echo "  wrote $OUT/q${q}_execution.txt"
done

echo "Done. Original results/ unchanged."
