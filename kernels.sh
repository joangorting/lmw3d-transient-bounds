#!/bin/bash
set -euo pipefail
cd "$1"
while IFS=$'\t' read -r name version hash; do
 test "$(shasum -a 256 "$(command -v "$name")" | cut -d' ' -f1)" = "$hash"
 echo "PIN $name $version"
done <tools.tsv
lake --wfail build
lake env leanchecker --fresh Transient
names=$(awk '/^theorem |^instance /{print "TD."$2}' Transient.lean)
lake env leanexport Transient -- $names > core.ndjson
test -s core.ndjson
nanoda_bin nanoda.json
con-ron --verified --jobs=2 core.ndjson
