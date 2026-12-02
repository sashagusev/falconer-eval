#!/bin/bash
# Upload the bundles written by make_bundles.sh to object storage.  The hidden and the
# calibration bundle go under their own prefixes so that access can be granted separately.
#   upload.sh BUNDLE_DIR s3://bucket/prefix
set -eu
B=${1:?bundle directory}; DEST=${2:?s3://bucket/prefix}
for b in public hidden calibration tools; do
  [ -d "$B/$b" ] || continue
  aws s3 sync "$B/$b" "$DEST/$b/" --only-show-errors
  aws s3 cp "$B/MANIFEST.$b.tsv" "$DEST/$b/MANIFEST.tsv" --only-show-errors
  echo "uploaded $b"
done
