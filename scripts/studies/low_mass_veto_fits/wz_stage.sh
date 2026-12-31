#!/bin/bash
# Run on submit82 with an active Engaging connection.
set -eo pipefail
export PATH="$HOME/.local/bin:$PATH"
eng-master
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8
remote=/home/david_w/orcd/pool/wmass/wz8_261221/inputs
cd "$base"
mkdir -p stage
card=cards/Combination_ZMassDileptonWMass/Combination.hdf5
test -s card_checks.json
test -s "$card"
sha=$(sha256sum "$card" | cut -d' ' -f1)
mkdir -p stage/"$sha"
dst=$remote/$sha
eng "mkdir -p $dst"
if [[ ! -f stage/"$sha"/done ]]; then
    split -b 256M -d -a 4 "$card" stage/"$sha"/part
    touch stage/"$sha"/done
fi
printf '%s\0' stage/"$sha"/part* | xargs -0 -P 4 -I% rsync -a --partial % "engaging:$dst/"
eng "set -e; cd $remote; cat $sha/part* > $sha.hdf5; echo '$sha  $sha.hdf5' | sha256sum -c -; mv -n $sha.hdf5 folded.hdf5; echo '$sha  folded.hdf5' | sha256sum -c -"
