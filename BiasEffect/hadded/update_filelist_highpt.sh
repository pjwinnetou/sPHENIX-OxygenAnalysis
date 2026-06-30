#!/bin/bash
# Update filelist_highpt.list with all files in ../outputRHIC_highpt/,
# excluding indices currently listed (running) in excludehighpt.list (condor_q dump).
# Excluded index = first positional arg after `condor_script.sh` on each job line.

set -euo pipefail

src_dir="../outputRHIC_highpt"
exclude_file="excludehighpt.list"
out_file="filelist_highpt.list"

if [[ ! -d "$src_dir" ]]; then
  echo "error: source dir not found: $src_dir" >&2
  exit 1
fi
if [[ ! -f "$exclude_file" ]]; then
  echo "error: exclude file not found: $exclude_file" >&2
  exit 1
fi

# Build a file of excluded basenames: out_job<idx>.root
exclude_names="$(mktemp)"
tmp="$(mktemp)"
trap 'rm -f "$exclude_names" "$tmp"' EXIT

awk '
  /condor_script\.sh[[:space:]]+[0-9]+/ {
    for (i = 1; i <= NF; i++) {
      if ($i == "condor_script.sh" && (i+1) <= NF && $(i+1) ~ /^[0-9]+$/) {
        printf("out_job%s.root\n", $(i+1));
        break;
      }
    }
  }
' "$exclude_file" | sort -u > "$exclude_names"

n_excluded=$(wc -l < "$exclude_names")
if [[ "$n_excluded" -gt 0 ]]; then
  echo "excluding $n_excluded indices"
else
  echo "no exclusions parsed from $exclude_file"
fi

if [[ "$n_excluded" -gt 0 ]]; then
  find "$src_dir" -maxdepth 1 -type f -name 'out_job*.root' -printf '%f\n' \
    | grep -Fxv -f "$exclude_names" \
    | sed "s|^|${src_dir}/|" \
    | sort > "$tmp"
else
  find "$src_dir" -maxdepth 1 -type f -name 'out_job*.root' -printf '%f\n' \
    | sed "s|^|${src_dir}/|" \
    | sort > "$tmp"
fi

mv "$tmp" "$out_file"
rm -f "$exclude_names"
trap - EXIT

n_total=$(find "$src_dir" -maxdepth 1 -type f -name 'out_job*.root' | wc -l)
n_kept=$(wc -l < "$out_file")
echo "wrote $out_file: kept $n_kept of $n_total files"
