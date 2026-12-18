#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
check() {
  python3 "$1" > "$work" && cmp "$work" "$2" || exit 1
  echo "PASS $1"
}
work=$(mktemp)

trap 'rm -f "$work"' EXIT
check example.py example.log
check gap.py gap.log
(cd left && check verify.py verify.log)
(cd central && check discrete.py discrete.log && python3 audit.py 23 > "$work" && cmp "$work" new.log && echo 'PASS audit.py 23')
(cd bridge && check run.py table.log && check check.py check.log)
