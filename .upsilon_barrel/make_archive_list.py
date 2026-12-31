from pathlib import Path
root=Path('.upsilon_barrel')
paths=[]
for folder in [Path('.'),Path('phi_shift')]:
    for filename in ['angular_map.hdf5','barrel_response.hdf5','barrel_response.json','upsilon_masked.hdf5',
                     'fitresults_observed.hdf5','fitresults_asimov.hdf5','barrel_observed.hdf5','masked_observed.json','masked_asimov.json']:
        paths.append(folder/filename)
paths.append(Path('detector_cells.npz'))
for pat in ('*.html','*.csv','*.json','*.png','*.pdf','*.log'):
    paths.extend(p.relative_to(root) for p in (root/'plots').glob(pat))
for p in paths:
    assert (root/p).is_file(),p
with (root/'archive.lst').open('w') as out:
    for p in sorted(paths): print(p,file=out)
print(len(paths),'final deliverables')
