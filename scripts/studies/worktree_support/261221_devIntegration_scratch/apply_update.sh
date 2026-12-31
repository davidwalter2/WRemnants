#!/bin/bash
# Bring the central checkout from the old dev head (OLD) to the pushed 261021_dev
# (NEW) while keeping all uncommitted local work.
#
# - Locally modified tracked files that the update also changes are merged 3-way
#   (base = OLD, local = working copy, theirs = NEW). Nothing is changed unless all
#   of them merge cleanly or have a resolution prepared for exactly their current
#   content (update/<NEW>/<file>.local and .merged).
# - Untracked files that the update adds: identical copies are dropped, differing
#   ones are kept as they are (afterwards they show up as modified).
# - Backups: a stash entry with all tracked changes and a tarball of the untracked
#   files that clash with the update, in backup_<time>/ next to this script.
#
# usage: DRYRUN=1 bash apply_update.sh   # checks and merge previews only
#        bash apply_update.sh            # backups, then update
set -euo pipefail
HERE=/work/submit/david_w/WRemnants_wt/261221_devIntegration_scratch
REPO=/work/submit/david_w/WRemnants
OLD=${OLD:-464905d6fa4a0d3acc63c04a23703389d51a9b33}
NEW=${NEW:-9a7d9c445d48df3dd62aacc14fededdc35b95348}
PREP=$HERE/update/${NEW:0:8}

cd "$REPO"
fail() { echo "ABORT: $*" >&2; exit 1; }
NEW=$(git rev-parse --verify "$NEW^{commit}") || fail "unknown commit $NEW (git fetch origin first)"
DATA_OLD=$(git rev-parse "$OLD:wremnants-data")
DATA_NEW=$(git rev-parse "$NEW:wremnants-data")
[ "$(git symbolic-ref --short HEAD)" = 261021_dev ] || fail "not on 261021_dev"
[ "$(git rev-parse HEAD)" = "$OLD" ] || fail "HEAD is not $OLD"
git merge-base --is-ancestor "$OLD" "$NEW" || fail "$NEW does not contain $OLD"
[ "$(git -C wremnants-data rev-parse HEAD)" = "$DATA_OLD" ] || fail "wremnants-data not at $DATA_OLD"
[ -z "$(git diff --cached --name-only)" ] || fail "staged changes present"
for s in narf rabbit wums; do
    [ "$(git rev-parse "$OLD:$s")" = "$(git rev-parse "$NEW:$s")" ] \
        || echo "NOTE: the $s pin changes; update that submodule separately"
done

mapfile -t overlap < <(comm -12 <(git diff --name-only "$OLD" "$NEW" | sort) <(git diff --name-only | sort))
mapfile -t added < <(git diff --name-only --diff-filter=A "$OLD" "$NEW")
same=() keep=()
for f in "${added[@]}"; do
    [ -e "$f" ] || [ -L "$f" ] || continue
    [ -f "$f" ] && [ ! -L "$f" ] || fail "update adds $f, which exists locally as a non-file"
    if git show "$NEW:$f" | cmp -s - "$f"; then same+=("$f"); else keep+=("$f"); fi
done

ts=$(date +%y%m%d_%H%M%S)
work=$HERE/tmp_$ts
mkdir -p "$work"
conflicts=()
for f in "${overlap[@]}"; do
    [ -f "$f" ] || fail "locally modified $f is not a regular file (deleted or a submodule?)"
    git cat-file -e "$NEW:$f" 2>/dev/null || fail "locally modified $f is deleted by the update"
    key=${f//\//__}
    cp "$f" "$work/$key.local"
    if [ -f "$PREP/$key.local" ] && cmp -s "$f" "$PREP/$key.local"; then
        cp "$PREP/$key.merged" "$work/$key.merged"
        echo "prepared resolution: $f"
        continue
    fi
    git show "$OLD:$f" > "$work/$key.base"
    git show "$NEW:$f" > "$work/$key.new"
    cp "$f" "$work/$key.merged"
    if git merge-file -L "local" -L "old dev" -L "new dev" "$work/$key.merged" "$work/$key.base" "$work/$key.new"; then
        echo "clean merge: $f"
    else
        conflicts+=("$f")
        echo "CONFLICT: $f (preview with markers: $work/$key.merged)"
    fi
done
echo "untracked files added by the update: ${#same[@]} identical (dropped), ${#keep[@]} differing (kept as they are)"
for f in "${keep[@]}"; do echo "  keep local: $f"; done
[ ${#conflicts[@]} -eq 0 ] || fail "resolve the conflicts above by hand; nothing was changed (previews in $work)"
[ -z "${DRYRUN:-}" ] || { echo "dry run: all checks passed, previews in $work"; exit 0; }

# The working copy must not have changed while the merges were computed.
for f in "${overlap[@]}"; do
    cmp -s "$f" "$work/${f//\//__}.local" || fail "$f changed during the merge; rerun"
done

backup=$HERE/backup_$ts
mkdir -p "$backup"
msg="$ts backup before dev update to ${NEW:0:8} (tracked changes)"
sha=$(git stash create "$msg")
git stash store -m "$msg" "$sha"
echo "stash entry: $sha"
if [ $((${#same[@]} + ${#keep[@]})) -gt 0 ]; then
    printf '%s\n' "${same[@]}" "${keep[@]}" | sed '/^$/d' > "$backup/untracked_clashes.txt"
    tar czf "$backup/untracked_clashes.tar.gz" -T "$backup/untracked_clashes.txt"
    echo "untracked clashes saved in $backup/untracked_clashes.tar.gz"
fi

for f in "${keep[@]}"; do mkdir -p "$work/keep/$(dirname "$f")"; mv "$f" "$work/keep/$f"; done
for f in "${same[@]}"; do rm "$f"; done
if [ ${#overlap[@]} -gt 0 ]; then git checkout -- "${overlap[@]}"; fi
git merge --ff-only --quiet "$NEW"
for f in "${overlap[@]}"; do cp "$work/${f//\//__}.merged" "$f"; done
for f in "${keep[@]}"; do mv "$work/keep/$f" "$f"; done
git -C wremnants-data merge --ff-only --quiet "$DATA_NEW"

[ "$(git rev-parse HEAD)" = "$NEW" ] || fail "HEAD not at $NEW after the update"
echo "updated to $(git log --oneline -1 HEAD)"
echo "locally modified files now: $(git diff --name-only | wc -l)"
git submodule status
