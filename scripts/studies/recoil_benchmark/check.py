"""Compare actual TFLite signatures, including all statistical variations."""
from pathlib import Path
import sys
import numpy as np
import narf.tfliteutils
import tensorflow as tf

root = Path('/work/submit/david_w/RecoilCalibration/data/highPU_DeepMETPVRobust')
def load(path):
    model = tf.lite.Interpreter(model_path=str(path/'model_mc_data.tflite'), num_threads=1)
    sigs = model.get_signature_list()
    calls = {s:model.get_signature_runner(s) for s in sigs}
    def call(s, *args):
        vals = calls[s](**dict(zip(sigs[s]['inputs'], map(np.float64, args))))
        return [vals[k] for k in sigs[s]['outputs']]
    print(path, list(sigs), call('meta'))
    return sigs, call

for tag in sys.argv[1:]:
    a, f = load(Path(str(root)+'_v4_dilepton_wide') if tag.startswith('jaxwide') else Path('legacy') if tag in ('jaxstrict','jaxold') else Path('tfnew') if tag in ('jaxlinearnew','jaxnew') else root)
    b, g = load(Path(tag))
    print('names identical', a==b, 'missing',set(a)-set(b))
    for region, us in [('core', [-60,-30,-10,-1,0,2,12,35,65]),('tails',[-150,-90,-80,-79.99,79.99,80,90,150])]:
        for s in sorted(a.keys() & b.keys() - {'meta'}):
            diffs = []
            for pt in [0,1,5,15,30,60,85,100,150]:
                for u in us:
                    args = [pt,u,-u] if s.startswith('base') else [pt,u]
                    x,y = f(s,*args),g(s,*args)
                    diffs.append([np.max(np.abs(i-j)) if i.shape==j.shape else np.inf for i,j in zip(x,y)])
            print(region,s,'max abs',np.max(diffs,axis=0))
    for pt in [0,1,5,15,30,60,85,100,120,150,200,380]:
        samples = [(u,*f('base_transform',pt,u,-u),*g('base_transform',pt,u,-u)) for u in [-60,-30,-10,-1,0,2,12,35,65]]
        print('scan',pt,max((max(abs(p-r),abs(q-s)),u,float(p),float(r),float(q),float(s)) for u,p,q,w,r,s,v in samples), 'stat',max(np.max(abs(w-v)) for u,p,q,w,r,s,v in samples))
    for u in [10,90]:
        for fn in (f,g):
            p,q,w = fn('base_transform',20,u,-u)
            print(u,p,q,w.shape,w.min(),w.max())
