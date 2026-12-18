#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
sha256sum -c SHA256SUMS --quiet
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp -R checks *.py *.log "$work/"
cp "${1:-table-row.tex}" "$work/main.tex"
(
cd "$work"
sh checks/replay.sh > fresh
cmp fresh verified.log
cat fresh
for script in stop crossing bridge_alt reverse compare decision demand global scale cert strip block prefix poly; do
  log=$script
  case $script in crossing) log=cross;; bridge_alt) log=bridge;; esac
  python3 "$script.py" > fresh
  cmp fresh "$log.log"
  echo "PASS $script.py"
done
)
cmp "$work/alt.csv" alt.csv
echo 'PASS alt.csv'
