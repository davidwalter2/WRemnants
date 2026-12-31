#!/bin/bash
# usage: smoke709_std.sh <outdir> <log>   (run inside the container from the worktree)
export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=diff.ignoreSubmodules GIT_CONFIG_VALUE_0=all
mkdir -p $1
python scripts/histmakers/mz_dilepton.py -o $1 -j 32 --maxFiles 1 --forceDefaultName --axes mll ptll --postfix std --excludeProcs QCD Ztautau10to50_2016PostVFP > $2 2>&1
echo "std exit $?"
