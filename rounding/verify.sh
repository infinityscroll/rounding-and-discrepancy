#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
for name in core triangles directions pipage moment reduction cover signs projective; do
  python3 -B "checks/$name.py" >"$work/$name.log"
  diff -u "checks/$name.log" "$work/$name.log"
  tail -n 6 "$work/$name.log"
done
echo 'All checks reproduced.'
