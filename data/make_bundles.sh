#!/bin/bash
# Split the evaluation directory into the data bundles and write their manifests.
#
#   make_bundles.sh EVAL_DIR OUT_DIR [plan|build]
#       EVAL_DIR  the evaluation directory that holds data/ and tasks/*/{expected,truth,calib}
#       OUT_DIR   where the file lists (and, with "build", archives and manifests) are written
#       plan      (default) classify every file and print a summary: review it before building
#       build     copy each bundle to a staging tree, strip site details from text files,
#                 write one archive per bundle and top-level directory, with checksums
#   environment:  SANITIZE  a sed script (-E syntax) that replaces the recording site's paths and
#                           host names; it must map the evaluation directory to __EVAL__
#                           (fetch.sh puts the real location back in the input files that need it)
#                 SITE_PATTERN  an extended regular expression that matches those paths and host
#                           names: files that contain a match are rewritten with SANITIZE, and the
#                           build reports how many text files still match afterwards
#                 ONLY      with "build": an extended regular expression of top-level directories
#                           (e.g. tasks/02_ldsc_regression); only their archives are rebuilt and
#                           their manifest lines replaced (after re-recording one task)
#
# A file goes to the first class it matches: excluded, hidden, calibration, else public
# (exclude_patterns.txt, hidden_patterns.txt, calibration_patterns.txt next to this script;
# OUT_DIR/hidden_extra.txt, if present, lists further hidden files: see hidden_extra.py).
# The published programs (tools/) are listed separately as the "tools" bundle.
set -u
EVAL=$(cd "${1:?evaluation directory}" && pwd); OUT=${2:?output directory}; MODE=${3:-plan}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
pat() { grep -v '^#' "$HERE/$1" | grep -v '^$' | paste -sd'|' -; }
EX=$(pat exclude_patterns.txt); HI=$(pat hidden_patterns.txt); CA=$(pat calibration_patterns.txt)
cd "$EVAL" || exit 1
{ find data \( -type f -o -type l \); find tasks -path '*/expected/*' \( -type f -o -type l \); find tasks -path '*/truth/*' \( -type f -o -type l \); find tasks -path '*/calib/*' \( -type f -o -type l \); } 2>/dev/null | sort > "$OUT/all.txt"
touch "$OUT/hidden_extra.txt"
grep -E "$EX" "$OUT/all.txt" > "$OUT/excluded.txt"
grep -vE "$EX" "$OUT/all.txt" > "$OUT/kept.txt"
{ grep -E "$HI" "$OUT/kept.txt"; grep -Fxf "$OUT/hidden_extra.txt" "$OUT/kept.txt"; } | sort -u > "$OUT/hidden.txt"
grep -Fxvf "$OUT/hidden.txt" "$OUT/kept.txt" | grep -E "$CA" > "$OUT/calibration.txt"
grep -Fxvf "$OUT/hidden.txt" "$OUT/kept.txt" | grep -vE "$CA" > "$OUT/public.txt"
find tools \( -type f -o -type l \) 2>/dev/null | grep -vE "(^|/)(env|raiss_env|kernels)(/|$)|__pycache__|\.pyc$" | sort > "$OUT/tools.txt"
for b in public hidden calibration tools excluded; do
  n=$(wc -l < "$OUT/$b.txt"); s=$(tr '\n' '\0' < "$OUT/$b.txt" | du -ch --files0-from=- 2>/dev/null | tail -1 | cut -f1)
  printf "%-12s %7d files %8s\n" $b $n "${s:-0}"
done
echo; echo "per bundle and directory (files):"
for b in public hidden calibration; do awk -F/ -v b=$b '{k=$1"/"$2; if ($1=="tasks") k=$1"/"$2"/"$3"/"$4; n[k]++} END{for (k in n) printf "  %-12s %-52s %d\n", b, k, n[k]}' "$OUT/$b.txt" | sort; done
[ "$MODE" = build ] || { echo; echo "plan only: review $OUT/*.txt, then run again with 'build'"; exit 0; }

SAN=${SANITIZE:-}; [ -z "$SAN" ] || [ -f "$SAN" ] || { echo "SANITIZE=$SAN not found" >&2; exit 1; }
SITE=${SITE_PATTERN:-}; [ -z "$SAN" ] || [ -n "$SITE" ] || { echo "SANITIZE needs SITE_PATTERN (a regular expression matching the site's paths and host names)" >&2; exit 1; }
[ -n "$SITE" ] || SITE='__no_site_pattern__'
ONLY=${ONLY:-}; STAGE=$OUT/stage${ONLY:+.only}
[ -z "$ONLY" ] || [ ! -e "$STAGE" ] || { echo "$STAGE exists (left by an earlier partial build): remove it first" >&2; exit 1; }
for b in public hidden calibration tools; do
  ST=$STAGE/$b; mkdir -p "$ST" "$OUT/$b"; LIST=$OUT/$b.txt
  if [ -n "$ONLY" ]; then
    LIST=$OUT/$b.only.txt; grep -E "^($ONLY)(/|$)" "$OUT/$b.txt" > "$LIST"
    [ -s "$LIST" ] || { echo "$b: no files under $ONLY"; continue; }
    touch "$OUT/MANIFEST.$b.tsv" "$OUT/$b/EVAL_PLACEHOLDER.list"
    grep -vE "^($ONLY)(/|$)" "$OUT/$b/EVAL_PLACEHOLDER.list" > "$OUT/$b/EVAL_PLACEHOLDER.keep"
  else
    : > "$OUT/MANIFEST.$b.tsv"; : > "$OUT/$b/EVAL_PLACEHOLDER.keep"; : > "$OUT/$b/EVAL_PLACEHOLDER.list"
  fi
  tar cf - -T "$LIST" | tar xf - -C "$ST"
  if [ -n "$SAN" ]; then ( cd "$ST" || exit 1
    # plain-text files: rewrite in place where a site string occurs; gzip text: the same through zcat
    find . -type f ! -name '*.gz' -size -200M -print0 | xargs -0 -r grep -IlE "$SITE" 2>/dev/null | while read -r f; do sed -E -i -f "$SAN" "$f"; done
    find . -type f -name '*.gz' -size -200M -print0 | xargs -0 -r zgrep -lE "$SITE" 2>/dev/null | while read -r f; do
      zcat "$f" | sed -E -f "$SAN" | gzip -n > "$f.tmp" && mv "$f.tmp" "$f"; done
    # the first column of the analysis lists of task 13 names the calibration solution's converted files
    for f in data/smr/*/analyses.tsv; do [ -f "$f" ] && awk -F'\t' 'BEGIN{OFS="\t"} /^#/{print; next} {$3="-"; print}' "$f" > "$f.tmp" && mv "$f.tmp" "$f"; done
    { cat "$OUT/$b/EVAL_PLACEHOLDER.keep"; grep -rIl '__EVAL__' data 2>/dev/null | sed 's#^\./##'; } | sort -u > "$OUT/$b/EVAL_PLACEHOLDER.list" ) ; fi
  rm -f "$OUT/$b/EVAL_PLACEHOLDER.keep"
  left=$( cd "$ST" && grep -rIlE "$SITE" . 2>/dev/null | wc -l )
  for top in $(cut -d/ -f1-2 "$LIST" | sort -u); do
    name=$(echo "$top" | tr '/' '_')
    tar czf "$OUT/$b/$name.tar.gz" -C "$ST" "$top"
    line=$(printf "%s\t%s\t%s\t%s" "$name.tar.gz" "$(stat -c %s "$OUT/$b/$name.tar.gz")" "$(sha256sum "$OUT/$b/$name.tar.gz" | cut -d' ' -f1)" "$(grep -cE "^$top(/|$)" "$OUT/$b.txt")")
    # replace the archive's manifest line in place, or append it
    awk -F'\t' -v n="$name.tar.gz" -v l="$line" '$1==n{print l; d=1; next} {print} END{if(!d) print l}' "$OUT/MANIFEST.$b.tsv" > "$OUT/MANIFEST.$b.tmp" && mv "$OUT/MANIFEST.$b.tmp" "$OUT/MANIFEST.$b.tsv"
  done
  [ -f "$OUT/$b/MANIFEST.tsv" ] && cp "$OUT/MANIFEST.$b.tsv" "$OUT/$b/MANIFEST.tsv"     # the copy next to the archives
  echo "$b: $(wc -l < "$OUT/MANIFEST.$b.tsv") archives, $(du -sh "$OUT/$b" | cut -f1); text files still naming the recording site: $left"
done
# a partial build leaves no staging tree behind (the next one refuses to start if it finds one)
if [ -n "$ONLY" ] && [ -d "$OUT/stage.only" ]; then rm -rf "$OUT/stage.only"; fi
