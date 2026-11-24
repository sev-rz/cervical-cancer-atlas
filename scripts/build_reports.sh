#!/usr/bin/env bash
# Rebuild the report PDFs kept in docs/report/pdf/ (rule: the repo PDFs must always match the report sources).
# - literature_report: built here with tectonic (needs no figures).
# - atlas_report: its figures live on the cluster, so it is built there; this script copies the newest cluster build that has
#   been pulled to this machine (~/Desktop/cervical_report_new or ~/Desktop/cervical_report) and warns when the repo PDF is older
#   than the .tex source.
set -u
cd "$(git rev-parse --show-toplevel)"
out=docs/report/pdf; mkdir -p "$out"
if command -v tectonic >/dev/null; then
  tmp=$(mktemp -d); cp docs/report/literature_report.tex "$tmp"/ && (cd "$tmp" && tectonic literature_report.tex >/dev/null 2>&1) && cp "$tmp/literature_report.pdf" "$out/literature_report.pdf" && echo "built literature_report.pdf" || echo "WARNING: literature report failed to build"
  rm -rf "$tmp"
else echo "WARNING: tectonic not found, literature PDF not rebuilt"; fi
best=""
for f in "$HOME/Desktop/cervical_report_new/atlas_report.pdf" "$HOME/Desktop/cervical_report/atlas_report.pdf"; do
  [ -f "$f" ] && { [ -z "$best" ] || [ "$f" -nt "$best" ]; } && best="$f"
done
if [ -n "$best" ] && { [ ! -f "$out/atlas_report.pdf" ] || [ "$best" -nt "$out/atlas_report.pdf" ]; }; then cp "$best" "$out/atlas_report.pdf" && echo "copied newer atlas_report.pdf from $best"; fi
if [ -f docs/report/atlas_report.tex ] && [ docs/report/atlas_report.tex -nt "$out/atlas_report.pdf" ]; then
  echo "WARNING: docs/report/pdf/atlas_report.pdf is OLDER than atlas_report.tex - rebuild on the cluster and pull it (scp), then rerun scripts/build_reports.sh"
fi
exit 0
