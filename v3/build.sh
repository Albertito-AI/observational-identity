#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1798416000
python3 -B experiments.py > checks.txt
for pass in 1 2 3
do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode Observational_Identity_III.tex > build.log
done
