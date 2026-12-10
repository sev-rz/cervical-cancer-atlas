#!/usr/bin/env bash
# Rebuild the two committed PDFs with tectonic (rule: the repo PDFs always match their sources):
#   docs/report/cervical_atlas_report.tex  -> docs/report/pdf/cervical_atlas_report.pdf  (figures in docs/report/figures/)
#   docs/literature/literature_review.tex  -> docs/literature/literature_review.pdf      (bibliography inside the .tex)
# A PDF is rebuilt only when its source (or a report figure) is newer, so an unchanged report does not produce a new binary on
# every commit, and it is replaced only when the build succeeds.
set -u
cd "$(git rev-parse --show-toplevel)"
command -v tectonic >/dev/null || { echo "WARNING: tectonic not found, report PDFs not rebuilt"; exit 0; }
build() {  # build <tex> <pdf> [other inputs...]
  local tex=$1 pdf=$2; shift 2
  if [ -f "$pdf" ] && [ -z "$(find "$tex" "$@" -newer "$pdf" 2>/dev/null | head -1)" ]; then return; fi
  local tmp; tmp=$(mktemp -d)
  if tectonic -o "$tmp" "$tex" >"$tmp/build.log" 2>&1; then
    mkdir -p "$(dirname "$pdf")" && cp "$tmp/$(basename "${tex%.tex}").pdf" "$pdf" && echo "built $pdf"
  else
    echo "WARNING: $tex failed to build; $pdf not replaced"; tail -n 15 "$tmp/build.log"
  fi
  rm -rf "$tmp"
}
build docs/report/cervical_atlas_report.tex docs/report/pdf/cervical_atlas_report.pdf docs/report/figures
build docs/literature/literature_review.tex docs/literature/literature_review.pdf
exit 0
