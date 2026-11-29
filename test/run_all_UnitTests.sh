#!/usr/bin/env bash

# Run every installed unit test and exit with a non-zero status if any fails.

cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1

# the tests read these folders relative to the working directory
links=()
trap 'for ilink in "${links[@]}"; do rm -f "$ilink"; done' EXIT
for ifolder in eps09 tables
do
    if [ ! -e "$ifolder" ]
    then
        ln -s "../$ifolder" "$ifolder" || exit 1
        links+=("$ifolder")
    fi
done

shopt -s nullglob
tests=(unittest_*.e)
if [ ${#tests[@]} -eq 0 ]
then
    echo "No unit test executables found in $PWD"
    exit 1
fi

failed=()
for iexe in "${tests[@]}"
do
    echo "Running Unit Tests for $iexe ... "
    "./$iexe" || failed+=("$iexe")
done

if [ ${#failed[@]} -gt 0 ]
then
    echo "Failed unit tests: ${failed[*]}"
    exit 1
fi
echo "All ${#tests[@]} unit test executables passed"
