import numpy as np, tensorflow as tf
p="wremnants-data/data/calibration/muon_response.tflite"
it=tf.lite.Interpreter(model_path=p)
out={}
for d in it.get_tensor_details():
    try:
        v=it.get_tensor(d['index'])
    except Exception: continue
    if v.size<10: print(d['index'],d['name'][:70],v.ravel())
    else: out[d['name']]=v
for k in ("Const_11","Const_5"):
    q=out[k]; print(k, q[1,:,20,25])
print("cdf",out["transpose_1"].ravel())
np.savez("/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261204_resolutionFolded/tflite_constants.npz", **{k.replace('/','_'):v for k,v in out.items()})
