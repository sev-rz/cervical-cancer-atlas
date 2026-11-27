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
# - patient_WNX004_report: built here with tectonic from the aggregate figures pulled to ~/Desktop/cervical_report_new/patient_WNX004/.
pfig="$HOME/Desktop/cervical_report_new/patient_WNX004"
if command -v tectonic >/dev/null && [ -d "$pfig" ]; then
  tmp=$(mktemp -d); mkdir -p "$tmp/figures"; cp docs/report/patient_WNX004_report.tex "$tmp"/; cp -R "$pfig" "$tmp/figures/patient_WNX004"
  (cd "$tmp" && tectonic patient_WNX004_report.tex >/dev/null 2>&1) && cp "$tmp/patient_WNX004_report.pdf" "$out/patient_WNX004_report.pdf" && echo "built patient_WNX004_report.pdf" || echo "WARNING: patient report failed to build"
  rm -rf "$tmp"
else echo "WARNING: patient report not rebuilt (needs tectonic and $pfig)"; fi
for name in atlas_report; do
  best=""
  for f in "$HOME/Desktop/cervical_report_new/atlas_report_build/$name.pdf" "$HOME/Desktop/cervical_report_new/$name.pdf" "$HOME/Desktop/cervical_report/$name.pdf"; do
    [ -f "$f" ] && { [ -z "$best" ] || [ "$f" -nt "$best" ]; } && best="$f"
  done
  if [ -n "$best" ] && { [ ! -f "$out/$name.pdf" ] || [ "$best" -nt "$out/$name.pdf" ]; }; then cp "$best" "$out/$name.pdf" && echo "copied newer $name.pdf from $best"; fi
  if [ -f docs/report/$name.tex ] && [ docs/report/$name.tex -nt "$out/$name.pdf" ]; then
    echo "WARNING: docs/report/pdf/$name.pdf is OLDER than $name.tex - rebuild on the cluster and pull it, then rerun scripts/build_reports.sh"
  fi
done
exit 0
