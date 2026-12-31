from pathlib import Path
import json
import h5py
import numpy as np
path=Path(__file__).resolve().parent
rng=np.random.default_rng(2090)
states=["Y1S","Y2S","Y3S"]
procs=[*states,"DY2to10","DY10to50","UpsilonFeedIn","Ztautau","Wmunu","Wtaunu","Top","Diboson","PhotonInducedGG","PhotonInducedQG"]
n=48
ref=np.array([1.,2/3,0.,0.])
response=rng.uniform(-.02,.02,(4,1,1,4,n))
response[:,:,:,0]+=.06
bins=np.arange(n)
xsec=rng.uniform(.05,.16,(len(procs),n))
xsec[:3]=np.einsum('h,shb->sb',ref,response[:3,0,0])
v=rng.uniform(.000001,.00001,xsec.shape)
with h5py.File(path/"old.hdf5","w") as f:
 f.attrs.update(processes=json.dumps(procs),helicity_order=json.dumps(["UL","A0","A1","A2"]),map_sha256="toy",nquantiles=1,n_costheta_bins=1,n_phi_bins=1,phi_origin_rad=0.)
 f["gen_pt_edges"]=[0,np.inf];f["gen_absy_edges"]=[0,2.4];f["data"]=(16806.8*xsec.sum(axis=0)).round()
 f["detector_cells"]=np.vstack([np.repeat([1,2],n//2),np.zeros((5,n))]).T.astype(int)
 f["nominal_pb"]=xsec;f["sumw2_pb2"]=v;f["reference_ul_pb"]=np.ones((3,1,1));f["gen_moment_estimates_pb"]=np.ones((3,1,1,4))*ref
 f["response_per_pb"]=response[:3]
 syst=f.create_group("detector_systematics_pb"); pre=f.create_group("signal_prefiring_response_per_pb")
 for i,state in enumerate(procs):
  g=syst.create_group(state)
  for side,factor in (("Up",.006),("Down",-.003)):
   g["muonL1PrefireSyst"+side]=xsec[i]*factor
   if not i: pre["muonL1PrefireSyst"+side]=response[:3]*factor
with h5py.File(path/"dy.hdf5","w") as d:
 d.attrs.update(dy_phase_space="synthetic",map_sha256="toy");d["gen_pt_edges"]=[0,np.inf];d["gen_absy_edges"]=[0,2.4];d["dy_gen_mass_edges_GeV"]=[8,12]
 d["reference_helicity_pb"]=np.array([2.1,.9,.1,.3]).reshape(1,1,4)
 d["response_per_pb"]=response[3]
 for p,frac in (("DY",.8),("DYFeedIn",.2)):
  d["measured_pb/"+p]=frac*xsec[3:5].sum(axis=0)
  d["sumw2_pb2/"+p]=frac*v[3:5].sum(axis=0)
  for side,factor in (("Up",.006),("Down",-.003)):
   d["detector_systematics_pb/"+p+"/muonL1PrefireSyst"+side]=frac*factor*xsec[3:5].sum(axis=0)
   d["detector_systematics_pb/"+p+"/DYscale"+side]=frac*factor*xsec[3:5].sum(axis=0)*np.sin(bins)
   if p=="DY": d["dy_response_systematics_per_pb/muonL1PrefireSyst"+side]=response[3]*factor
