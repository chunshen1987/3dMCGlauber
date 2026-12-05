#!/bin/bash
# usage: REPO=/path/to/3dMCGlauber WORK=/scratch/dir run.sh outdir nev proj targ roots [param=value ...]
# WORK must contain a copy of tables/ (see CLAUDE.md about cache_tables).
out=$1; nev=$2; p=$3; t=$4; rs=$5; shift 5
mkdir -p "$WORK/runs/$out" && cd "$WORK/runs/$out" || exit 1
ln -sfn "$WORK/tables" tables
"$REPO/build/src/3dMCGlb.e" "$nev" "$REPO/input" 11 Projectile="$p" Target="$t" \
    roots="$rs" batch_density_output=0 "$@" > log.txt 2>&1
echo "$out exit=$? nfiles=$(ls | grep -c strings_event)"
