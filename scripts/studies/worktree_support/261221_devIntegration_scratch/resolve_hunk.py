"""Resolve one conflict hunk of a file with merge markers (merge or diff3 style).

usage: python resolve_hunk.py <file> <hunk index (0-based)> <ours|theirs|ours+theirs|theirs+ours|@replacement_file>

The hunk index counts the hunks still present in the file.
"""

import sys

path, idx, how = sys.argv[1], int(sys.argv[2]), sys.argv[3]
lines = open(path).read().splitlines(keepends=True)

hunks = []
i = 0
while i < len(lines):
    if lines[i].startswith("<<<<<<< "):
        start = i
        base = mid = None
        j = i + 1
        while not lines[j].startswith(">>>>>>> "):
            if lines[j].startswith("||||||| ") and base is None and mid is None:
                base = j
            elif lines[j].rstrip("\n") == "=======" and mid is None:
                mid = j
            j += 1
        hunks.append((start, base, mid, j))
        i = j + 1
    else:
        i += 1

start, base, mid, end = hunks[idx]
ours = lines[start + 1 : (base if base is not None else mid)]
theirs = lines[mid + 1 : end]
if how == "ours":
    new = ours
elif how == "theirs":
    new = theirs
elif how == "ours+theirs":
    new = ours + theirs
elif how == "theirs+ours":
    new = theirs + ours
elif how.startswith("@"):
    new = open(how[1:]).read().splitlines(keepends=True)
else:
    raise SystemExit(f"unknown resolution {how}")
lines[start : end + 1] = new
open(path, "w").write("".join(lines))
print(f"{path}: hunk {idx} of {len(hunks)} -> {how}; {len(hunks) - 1} left")
