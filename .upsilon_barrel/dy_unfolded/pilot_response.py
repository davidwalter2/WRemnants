import sys, argparse,json,glob
from pathlib import Path
sys.path.insert(0,"scripts/studies/quarkonia")
from build_upsilon_dy_response import selected,fill,angular_checks,AngularMap,np
wd=Path('.upsilon_barrel/dy_unfolded')
s=Path('.upsilon_barrel/prefire_bkg');truth=wd/'truth'
files=[]
for path in sorted(truth.glob('*.json')):
    proc=path.stem.split('_')[0]
    norm=json.loads((s/f'{proc}_normalization.json').read_text())
    files.append((proc,norm,s/(path.stem+'.root'),truth/path.stem,{}))
q=np.zeros((27,9));q[:,0]=1;q[:,1]=.2;q[:,3]=.1
grid=AngularMap.load('.upsilon_barrel/prefire_lumi/angular_map.hdf5')
b=fill(None,files,grid,27,q)
print(len(files),b['count'].sum(axis=1),b['reasons'].sum(axis=1),b['rsp'].shape,np.isfinite(b['drsp']).all(),flush=True)
