#!/bin/sh
# Builds the two PDFs in this folder. Needs LaTeX and the installed package.
set -e
docs=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$docs/../vignettes/trustFast.Rnw" "$tmp"
cd "$tmp"
R CMD Sweave --pdf trustFast.Rnw
cp trustFast.pdf "$docs/trustFast-guide.pdf"
R CMD Rd2pdf --no-preview --force --output="$docs/trustFast-manual.pdf" "$docs/.."
