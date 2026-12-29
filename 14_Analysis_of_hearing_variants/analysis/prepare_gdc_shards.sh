#!/usr/bin/env bash
# Stream the GDC archive into the uncompressed chromosome tables used by run_all.R.
set -euo pipefail
export LC_ALL=C
input=$1
tmp=$2
target="$tmp/gdc_shards"
selector="$(dirname "$0")/select_gdc.awk"
key=$(stat -Lc '%s %Y' -- "$input")
shopt -s nullglob
shards=("$target"/gdc_*.tsv)
if [[ -s "$target/complete" && -s "$target/read_counts.tsv" &&
      $(<"$target/complete") == "$key" && ${#shards[@]} -gt 0 ]]; then
  echo "Reusing completed GDC overlap shards"
  exit 0
fi

mkdir -p "$tmp"
work=$(mktemp -d "$tmp/gdc_shards.XXXXXX")
gzip -dc -- "$input" | awk -v out="$work" -f "$selector"
[[ $(stat -Lc '%s %Y' -- "$input") == "$key" ]] || {
  echo "GDC input changed during preparation" >&2
  exit 1
}
printf '%s\n' "$key" > "$work/complete"
if [[ -e "$target" ]]; then
  mv -- "$target" "$(mktemp -d "$tmp/gdc_shards.old.XXXXXX")/shards"
fi
mv -T -- "$work" "$target"
cat "$target/read_counts.tsv"
