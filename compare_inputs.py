from rabbit.inputdata import FitInputData
import tensorflow as tf
import numpy as np

f1 = "/ceph/submit/data/user/d/david_w/Unfolding/250711_dilepton//ZMassDilepton_ptll_yll/ZMassDilepton.hdf5"
f2 = "/ceph/submit/data/user/d/david_w/Unfolding/250711_dilepton//ZMassDilepton_ptll_yll_poiAsNoi/ZMassDilepton.hdf5"

i1 = FitInputData(f1)
i2 = FitInputData(f2)

t1 = tf.reduce_sum(i1.logk, axis=1)
t2 = tf.reduce_sum(i2.logk, axis=1)

epsilon = 1e-5

shapes = {}
for c, info in i1.channel_info.items():
    shapes[c] = [a.size for a in info["axes"]]

for i, s in enumerate(i1.systs):
    # print(f"Now at systematic {s}")

    v1 = tf.reduce_sum(i1.logk, axis=1)[...,0, i].numpy()
    v2 = tf.reduce_sum(i2.logk, axis=1)[...,0, i+100].numpy()

    r = v1/v2

    r = np.where((v2==0) & (v2==0), 1, r)

    # print(v2.sum()/v1.sum()-1)

    # if s== b'ScaleClos_correction_unc14':
    #     import pdb
    #     pdb.set_trace()

    mask = np.abs(r - 1.0) > epsilon
    if mask.sum()>0:
        print(f"Found {mask.sum()} values with significant deviation in channel {c}, systematic {s}")

        # start=0
        # for c, shap in shapes.items():
        #     stop = np.prod(shap)

        #     mask_c = np.reshape(mask[start:stop], shap)

        #     if mask_c.sum() > 0:
        #         print(f"Found {mask_c.sum()} values with significant deviation in channel {c}")

        #         # np.where(mask)

        #     start = stop


