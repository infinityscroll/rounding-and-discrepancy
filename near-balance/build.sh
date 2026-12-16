#!/bin/sh
set -eu
cd "$(dirname "$0")"
where=$(mktemp -d "${TMPDIR:-/tmp}/flat-paper.XXXXXXXX")
trap 'rm -rf "$where"' EXIT
trap 'exit 1' HUP INT TERM
export SOURCE_DATE_EPOCH=1797292800
export FORCE_SOURCE_DATE=1
for pass in 1 2 3; do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory="$where" main.tex >"$where/report" || { tail -36 "$where/report";exit 1; }
done
if grep -n -E 'Warning|Overfull|Undefined' "$where/main.log"; then exit 1; fi
mkdir -p output/pdf
cp "$where/main.pdf" output/pdf/near-balance.pdf
tail -3 "$where/report"
