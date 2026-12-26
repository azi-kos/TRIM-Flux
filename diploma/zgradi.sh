#!/usr/bin/env bash
# Zgradi diploma/izhod/diploma.docx iz poglavij. Uporaba: bash diploma/zgradi.sh
set -euo pipefail
cd "$(dirname "$0")"
REF="${REF:-predloga/fkkt_referenca.docx}"
[ -f "$REF" ] || python3 predloga/naredi_referenco.py
mkdir -p izhod
pandoc metadata.yaml poglavja/*.md \
  --from markdown \
  --citeproc --bibliography literatura/literatura.bib --csl pravila/fkkt-ul.csl \
  --reference-doc "$REF" \
  --number-sections \
  --resource-path=.:slike \
  -o izhod/diploma.docx
python3 predloga/razdelki.py izhod/diploma.docx metadata.yaml
echo "Zgrajeno: $(pwd)/izhod/diploma.docx"
