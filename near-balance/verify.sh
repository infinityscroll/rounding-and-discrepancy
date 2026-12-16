#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
for test in boxes eight density verify intervals fano six; do
  log="$test"
  if [ "$test" = verify ]; then log=verification; fi
  python3 -Bu "checks/$test.py" >"$work/$log.log"
  diff -u "checks/$log.log" "$work/$log.log"
  cat "$work/$log.log"
done
c++ -std=c++17 -O2 -Wall -Wextra checks/independent.cpp -o "$work"/independent
"$work"/independent > "$work"/independent.log
diff -u checks/independent.log "$work"/independent.log
cat "$work"/independent.log
c++ -std=c++17 -O3 -Wall -Wextra checks/seven.cpp -o "$work"/seven
"$work"/seven > "$work"/seven.log
diff -u checks/seven.log "$work"/seven.log
tail -1 "$work"/seven.log
echo 'All results match.'
