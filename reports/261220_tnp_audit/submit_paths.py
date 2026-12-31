"""Check expected public SubMIT storage roots for tag-and-probe and related samples."""
import json
from pathlib import Path

cms = Path('/ceph/submit/data/group/cms/store')
scratch = Path('/scratch/submit/cms')
nano = scratch / 'wmass/NanoAOD'
znano = cms / 'group/zmass/NanoAOD'
for base,patterns in [
    (scratch,['*','*/*','wmass/*/*','wmass/NanoAOD/*/*','wmass/NanoAOD/LowPU/*/*/*','wmass/NanoAOD/LowPU/*/*/*/*']),
    (cms,['*','wmass/*','wmass/*/*','wmass/NanoAOD/*/*','zmass/*','group/zmass/*','group/zmass/NanoAOD/*/*','data/Run2016[FGH]/*','mc/RunIISummer20UL16*/*']),
]:
    for pat in patterns:
        for path in sorted(base.glob(pat)):
            if not any(term in path.name.lower() for term in ['tagandprobe','tagprobe','tnp','muonia','upsilon']):
                continue
            if path.is_dir():
                print(path)
for root in [nano,znano]:
    for pat in ['MuOnia/Run2016*-UL2016_MiniAODv2_NanoAODv9*','Upsilon*Pt5*/*']:
        print(f"{root}/{pat}: {len(list(root.glob(pat)))} matching tags")
for d in sorted(Path('/ceph/submit/data/user/d/david_w/MC_Production').glob('261117_Upsilon*')):
    records=[json.loads(m.read_text()) for m in d.glob('results/mini_merged/*/*.json')]
    print(d.name, 'merged', len(records), 'bytes', sum(x['size'] for x in records), 'events',sum(x['events'] for x in records), 'uploaded',sum(bool(x.get('uploaded')) for x in records))
