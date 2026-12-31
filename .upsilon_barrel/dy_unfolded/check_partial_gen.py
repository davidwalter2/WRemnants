import sys,json
from pathlib import Path
sys.path.insert(0,'scripts/studies/quarkonia')
from build_upsilon_dy_response import generator,angular_checks,np
p=Path('.upsilon_barrel/dy_unfolded/truth');s=Path('.upsilon_barrel/prefire_bkg')
files=[]
for proc in ('dy2to10','dy10to50'):
 t=[(k,json.loads(k.read_text())) for k in p.glob(proc+'*.json')]
 norm=json.loads((s/f'{proc}_normalization.json').read_text())
 norm['pb_per_signed_event']*=norm['sign_sum']/sum(i['sign_sum'] for k,i in t)
 for a in ('input_entries','sign_sum'):norm[a]=sum(i[a] for k,i in t)
 files.extend((proc,norm,None,k.with_suffix(''),i) for k,i in t)
h,_,ang,_,stats=generator(files,27)
emp,minima=angular_checks(h,ang)
e=np.abs(emp-np.eye(9)[:,:4]);print(len(files),stats,'full generator relative density range',minima.min(),minima.max(),'matrix max marginal deformations',e.max(axis=0),'rates',h[:,0].reshape(9,3))
