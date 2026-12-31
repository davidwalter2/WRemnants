"""Keep one input in worker RAM across cmsRun trials, then release it.

This removes random shared-filesystem latency from the CPU comparison.
The only persistent event files are on Ceph.
"""
import os
from pathlib import Path
import shutil
import subprocess
import sys

p = Path(sys.argv[1])
assert 0 < p.stat().st_size < 9e9
with p.open("rb") as disk, os.fdopen(os.memfd_create("tnp-pilot"),"w+b") as ram:
    shutil.copyfileobj(disk,ram,16*1024**2)
    ram.flush()
    assert ram.tell()==p.stat().st_size
    env = dict(os.environ, CACHED=f"/proc/{os.getpid()}/fd/{ram.fileno()}")
    print("Read",p,ram.tell(),"bytes",flush=True)
    sys.exit(subprocess.call(sys.argv[2:],env=env))
