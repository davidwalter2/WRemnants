"""Test the independent high-purity Υ(2S,3S) mass spectra after the Υ(1S) track calibration."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot

from calibrate_upsilon_mass_response import EXCITED, MASS_EDGES, Y_EDGES, event_hash, fit_shape
from calibrate_upsilon_tracks import ETA, MUON_MASS, NAMES, corrected_pt
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT


def dimuon_mass(ptplus, ptminus, etap, etam, phip, phim):
    mp2 = MUON_MASS**2
    ppz = ptplus*np.sinh(etap)
    pmz = ptminus*np.sinh(etam)
    ep = np.sqrt(mp2 + ptplus**2 + ppz**2)
    em = np.sqrt(mp2 + ptminus**2 + pmz**2)
    return np.sqrt(2*(mp2 + ep*em - ppz*pmz - ptplus*ptminus*np.cos(phip-phim)))


def spectra(directory, pars):
    nslices = len(Y_EDGES) - 1
    nmass = len(MASS_EDGES) - 1
    # Twelve MC blocks support an independent finite-template error on residual shifts.
    mc = np.zeros((2, 12, 2, nslices, nmass))
    data = np.zeros((nslices, nmass))
    max_mass_diff = 0.
    for sample in ['data', *PB_PER_GEN_WEIGHT]:
        is_data = sample == 'data'
        paths = sorted(directory.glob(f'{sample}_*of*.root'))
        if not paths or len(paths) != int(paths[0].stem.split('of')[-1]):
            raise ValueError(f'Incomplete sample {sample} in {directory}')
        columns = ['cat','pt','y','mass','event','run','luminosityBlock']
        if not is_data:
            columns += ['matched','state','weight','prefireNom','genPlusPt','genMinusPt']
            columns += [f'reco{q}{v}' for q in ('Plus','Minus') for v in ('Pt','Eta','Phi')]
        print('Reading', sample, len(paths), flush=True)
        for path in paths:
            with uproot.open(path,num_workers=1,handler=uproot.source.file.MemmapSource) as f:
                if not json.loads(str(f['metadata'])).get('require_high_purity'):
                    raise ValueError(f'{path} predates highPurity')
                for a in f['Events'].iterate(columns,library='np',step_size=150000):
                    ay = abs(a['y'])
                    accepted = (((a['cat']==1)&(ay<1.25)) | ((a['cat']==2)&(ay>=1.25)&(ay<2.4)))
                    hashes = event_hash(a['event'],a['run'],a['luminosityBlock'])
                    keep = accepted & (a['pt']>=13) & (hashes%2==1)
                    if not is_data:
                        keep &= a['matched'] & ((a['state']==2)|(a['state']==3))
                    if not keep.any():
                        continue
                    sel = {k:v[keep] for k,v in a.items()}
                    iy = np.searchsorted(Y_EDGES[1:-1], ay[keep], side='right')
                    if is_data:
                        im = np.searchsorted(MASS_EDGES,sel['mass'],side='right')-1
                        valid=(im>=0)&(im<nmass)
                        np.add.at(data,(iy[valid],im[valid]),1)
                        continue
                    pp,pm,ep,em,phip,phim = (
                        sel[k].astype('d') for k in ('recoPlusPt','recoMinusPt','recoPlusEta','recoMinusEta','recoPlusPhi','recoMinusPhi')
                    )
                    rp,rm = (np.searchsorted(ETA[1:-1], abs(e)) for e in (ep,em))
                    cp=corrected_pt(pp,sel['genPlusPt'],rp,1,pars)
                    cm=corrected_pt(pm,sel['genMinusPt'],rm,-1,pars)
                    block=((hashes[keep]>>np.uint64(1))%12).astype(int)
                    state=sel['state'].astype(int)-2
                    w=sel['weight']*sel['prefireNom']*PB_PER_GEN_WEIGHT[sample]
                    nom=dimuon_mass(pp,pm,ep,em,phip,phim)
                    corrected=dimuon_mass(cp,cm,ep,em,phip,phim)
                    max_mass_diff=max(max_mass_diff,float(max(abs(nom-sel['mass']))))
                    if not np.all(np.isfinite(corrected)):
                        raise ValueError('Non-finite mass after track correction')
                    for j,mass in enumerate((nom,corrected)):
                        im=np.searchsorted(MASS_EDGES,mass,side='right')-1
                        valid=(im>=0)&(im<nmass)
                        np.add.at(mc[j],(block[valid],state[valid],iy[valid],im[valid]),w[valid])
    if max_mass_diff>0.0005:
        raise ValueError(f'Nominal four-vector recomputation differs by {max_mass_diff} GeV')
    return data,mc,max_mass_diff


def compare(data,mc):
    outcomes={}
    for j,label in enumerate(['nominal','track_corrected']):
        cells=[]
        for i,obs in enumerate(data):
            sample=mc[j,:,:,i].sum(axis=0)
            def fit(signal,degree=1,fixed=None):
                return fit_shape(obs,signal,[2,3],EXCITED,degree,fixed=fixed,separate=fixed is None)
            fixed=fit(sample,fixed=[0.,1.])
            floats=fit(sample)
            covdata=np.array(floats['data_stat_covariance'])
            replicas=np.array([np.ravel(fit(sample-b)['parameters']) for b in mc[j,:,:,i]])
            dev=replicas-replicas.mean(axis=0)
            covmc=dev.T@dev*(len(dev)-1)/len(dev)
            cells.append(dict(abs_y=Y_EDGES[i:i+2].tolist(),fixed=fixed,free=floats,
                              quadratic_continuum_fixed=fit(sample,degree=2,fixed=[0.,1.]),
                              residual_shape_errors_data_mc=np.sqrt(np.diag(covdata+covmc)).reshape(2,2).tolist(),
                              mc_stat_covariance=covmc.tolist()))
        outcomes[label]=dict(cells=cells,
                             fixed_deviance=sum(c['fixed']['deviance'] for c in cells),
                             ndof=sum(c['fixed']['ndof'] for c in cells))
    return outcomes


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    payload=args.directory/'kalman_track_response.json'
    raw=payload.read_bytes()
    model=json.loads(raw)
    if model['names']!=NAMES or model['eta_edges']!=ETA or 'optimizer' not in model:
        raise ValueError('Expected the exact high-purity Kalman track calibration')
    data,mc,max_diff=spectra(args.directory,np.array(model['values']))
    result=dict(inputs=str(args.directory),calibration_sha256=hashlib.sha256(raw).hexdigest(),calibration_parameters=model['values'],
                method='Held-out data and MC hash fold 1, original selected highPurity pairs. Matched 2S and 3S MC, all three stitched production slices and mapped prefiring. Correct each leg at fixed direction relative to its post-FSR matched generator pT, recompute invariant mass and condition on original reco rapidity and pT >=13 GeV. The conditional Poisson fit profiles the relative peak yields and smooth positive continuum. Within each 0.2 GeV mass bin, deviance uses 4 MeV subbins in the 9.8–10.68 GeV window. Residual shift and width precision includes held-out data and a 12-block MC jackknife; fixed-shape deviances exclude finite-template and calibration uncertainty.',
                max_nominal_fourvector_difference_GeV=max_diff,comparisons=compare(data,mc))
    tmp=args.output.with_suffix('.tmp')
    tmp.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    tmp.replace(args.output)
    print([(k,v['fixed_deviance'],v['ndof']) for k,v in result['comparisons'].items()])
