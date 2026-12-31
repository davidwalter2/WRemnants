import numpy as np, tensorflow as tf
p="/work/submit/david_w/WRemnants_wt/261204_cfFolding/wremnants-data/data/calibration/muon_response.tflite"
it=tf.lite.Interpreter(model_path=p)
#
print(it.get_input_details()); print(it.get_output_details())
print(it.get_signature_list())
for d in it.get_tensor_details():
    if np.prod(d['shape'])>=10:
        try:
            v=it.get_tensor(d['index']); print(d['index'],d['name'][:80],d['shape'],d['dtype'], v.ravel()[:4])
        except Exception as e: print(d['index'],d['name'][:80],d['shape'],'noval')
