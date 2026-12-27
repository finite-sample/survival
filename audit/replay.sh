#!/bin/sh
# Use the fork branches fetched in the audit README. Keep installations isolated.
set -eu
cd "$(dirname "$0")/.."
out=$(mktemp -d "${TMPDIR:-/tmp}/survival-replay.XXXXXXXX")
echo "Outputs in $out"
export MPLCONFIGDIR="$out/mpl"
run_case() {
    case_dir="$out/$1"
    mkdir -p "$case_dir/survival" "$case_dir/lib"
    git archive -o "$case_dir/src.tar" "$2"
    tar -xf "$case_dir/src.tar" -C "$case_dir/survival"
    R CMD INSTALL -l "$case_dir/lib" "$case_dir/survival" > "$case_dir/build.log" 2>&1
    R_LIBS="$case_dir/lib" Rscript --vanilla audit/export.R "$case_dir"
    python audit/compare.py "$case_dir" $3
}
run_case baseline 1de4ea1399f55cfc10b6b4c39448f5ee27460d3a ""
run_case patched ac94e2a568444f47030580be8815386d8519c706 --strict
