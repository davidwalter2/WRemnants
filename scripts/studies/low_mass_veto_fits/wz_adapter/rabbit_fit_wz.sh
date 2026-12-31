#!/usr/bin/env bash
# Source rabbit-verus-jax/setup.sh before invoking this with rabbit_fit.py arguments.
set -eu
export PYTHONPATH="$(dirname "$(realpath "$0")"):${PYTHONPATH:-}"
args=()
previous=
for arg in "$@"; do
    if [[ $previous == --paramModel && $arg == AxisExpPolyModel ]]; then
        arg=wz_poly.WZPoly
    fi
    args+=("$arg")
    previous=$arg
done
exec rabbit_fit.py "${args[@]}"
