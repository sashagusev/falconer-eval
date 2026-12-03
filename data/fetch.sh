#!/bin/bash
# Download one bundle, verify the checksums and unpack it.
#   fetch.sh SOURCE BUNDLE DEST      SOURCE = https://host/prefix (needs only curl), s3://bucket/prefix
#                                             (needs the aws client), or a local directory of bundles
#                                    BUNDLE = public | hidden | calibration | tools
#   public -> DEST = the model/ directory the model works in
#   hidden -> DEST = the private judging root (which already has the public bundle)
# With s3:// and no AWS credentials, set S3_OPTS=--no-sign-request.
set -eu
SRC=${1:?source}; B=${2:?bundle}; DEST=${3:?destination}; mkdir -p "$DEST"; DEST=$(cd "$DEST" && pwd)
SRC=${SRC%/}
case $SRC in
  s3://*) T=$(mktemp -d); aws s3 sync ${S3_OPTS:-} "$SRC/$B/" "$T/" --only-show-errors;;
  http://*|https://*)
          T=$(mktemp -d); curl -fsS -o "$T/MANIFEST.tsv" "$SRC/$B/MANIFEST.tsv"
          curl -fsS -o "$T/EVAL_PLACEHOLDER.list" "$SRC/$B/EVAL_PLACEHOLDER.list" 2>/dev/null || rm -f "$T/EVAL_PLACEHOLDER.list"
          while IFS=$'\t' read -r f size sha n; do
            curl -fsS --retry 3 -o "$T/$(basename "$f")" "$SRC/$B/$(basename "$f")"
          done < "$T/MANIFEST.tsv";;
  *)      T=$SRC/$B; [ -f "$T/MANIFEST.tsv" ] || cp "$SRC/MANIFEST.$B.tsv" "$T/MANIFEST.tsv";;
esac
while IFS=$'\t' read -r f size sha n; do
  a=$T/$(basename "$f"); [ "$(sha256sum "$a" | cut -d' ' -f1)" = "$sha" ] || { echo "checksum mismatch: $f" >&2; exit 1; }
  tar xzf "$a" -C "$DEST"
done < "$T/MANIFEST.tsv"
# a few input files list other input files by absolute path: point them at this copy
if [ -s "$T/EVAL_PLACEHOLDER.list" ]; then
  while read -r f; do [ -f "$DEST/$f" ] && sed -i "s#__EVAL__#$DEST#g" "$DEST/$f"; done < "$T/EVAL_PLACEHOLDER.list"
fi
echo "$B unpacked into $DEST"
