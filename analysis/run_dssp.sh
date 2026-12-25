#!/usr/bin/env bash
# Generate classic DSSP files alongside ColabFold PDB models.
set -euo pipefail
if [[ $# -ne 1 || ! -d "$1" ]]; then
    echo 'Usage: bash run_dssp.sh MODEL_DIRECTORY' >&2
    exit 2
fi
command -v mkdssp >/dev/null || { echo "mkdssp not found in PATH" >&2; exit 1; }
shopt -s nullglob
files=("$1"/*.pdb)
(( ${#files[@]} )) || { echo "No .pdb files found" >&2; exit 1; }
tmp=$(mktemp -d "$1/.dssp.XXXXXXXX")
trap 'rm -f "$tmp/model.dssp"; rmdir "$tmp"' EXIT
for pdb in "${files[@]}"; do
    out="${pdb%.pdb}.dssp"
    if [[ -s "$out" ]]; then
        printf 'Keeping existing %s\n' "$out"
        continue
    fi
    printf 'Processing %s\n' "$pdb"
    mkdssp "$pdb" "$tmp/model.dssp"
    grep -q '^  #  RESIDUE' "$tmp/model.dssp" || {
        echo "Expected classic DSSP text for $pdb" >&2
        exit 1
    }
    mv "$tmp/model.dssp" "$out"
done
