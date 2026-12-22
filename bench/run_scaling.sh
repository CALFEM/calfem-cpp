#!/usr/bin/env bash
#
# Problem-size sweep of cantilever3d: one process per solver and size (so that peak memory is per
# solver), results appended to a CSV file for plot_scaling.py.
#
#   bench/run_scaling.sh                       sizes 2 4 6 8 10 14 20, solvers cg and mf
#   bench/run_scaling.sh 4 8 16 32             other sizes (--size N: 10N x N x N bricks)
#   SOLVERS="cg mf direct" bench/run_scaling.sh 2 4 6
#
# Environment: BIN (default bin/bench/cantilever3d), CSV (default scaling.csv), SOLVERS (default
# "cg mf"), ARGS (extra options, e.g. "--repeat 3 --tol 1e-10"). The direct solver is only run up to
# DIRECT_MAX (default 8), its fill-in grows quickly.

set -euo pipefail

BIN=${BIN:-bin/bench/cantilever3d}
CSV=${CSV:-scaling.csv}
SOLVERS=${SOLVERS:-"cg mf"}
ARGS=${ARGS:-}
DIRECT_MAX=${DIRECT_MAX:-8}

if [ $# -gt 0 ]; then
    SIZES="$*"
else
    SIZES="2 4 6 8 10 14 20"
fi

if [ ! -x "$BIN" ]; then
    echo "run_scaling.sh: $BIN not found; build it with: cmake --preset bench && cmake --build --preset bench" >&2
    exit 1
fi

for size in $SIZES; do
    for solver in $SOLVERS; do
        if [ "$solver" = direct ] && [ "$size" -gt "$DIRECT_MAX" ]; then
            continue
        fi
        echo "size $size, solver $solver"
        # shellcheck disable=SC2086
        "$BIN" --size "$size" --solver "$solver" --csv "$CSV" --quiet $ARGS
    done
done

echo "Results in $CSV; plot them with: python3 bench/plot_scaling.py $CSV"
