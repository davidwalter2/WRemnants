#!/bin/bash
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=$HOME/.claude/skills/cms-plots/.venv/bin/python
"$py" evaluate_tnp.py /ceph/submit/data/user/d/david_w/WMassAnalysis/261222_tnp_rntuple --previous /ceph/submit/data/user/d/david_w/WMassAnalysis/261220_tnp_audit/paired --csv pilot.csv > checks.tmp.json
mv checks.tmp.json checks.json
"$py" render.py
