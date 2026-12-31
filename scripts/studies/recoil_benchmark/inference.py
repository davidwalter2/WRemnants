"""Time warm scalar calls through the Flex-backed Python signature runner."""
import time
import numpy as np
from check import load, root, Path
for label,path in [('production',Path(str(root)+'_v4_dilepton_wide')),('strict',Path('jaxwidestrict')),('default',Path('jaxwide'))]:
    sigs,call = load(path)
    for pt in [20,150,200,380]:
        p,q,w = call('base_transform',pt,10,-10)
        print(label,pt,p,q,'nonfinite',np.sum(~np.isfinite(w)), 'stat norm',np.linalg.norm(w-1))
    points = [(i%100,i%61-30,i%27-13) for i in range(300)]
    for name in ('base_transform','base_transform_no_unc'):
        for args in points[:20]:
            call(name,*args)
        times=[]
        for _ in range(5):
            t=time.perf_counter()
            for args in points:
                call(name,*args)
            times.append((time.perf_counter()-t)*1e6/len(points))
        print(label,name,'us/event',np.median(times),times)
