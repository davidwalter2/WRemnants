"""Compare central 1S core position and width in MuOnia and truth-matched MC."""
from pathlib import Path
import json
import numpy as np
from scipy.special import ndtr
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
import uproot
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT

edges = np.linspace(8.8, 10.8, 1001)
center = (edges[:-1] + edges[1:]) / 2
pt_intervals = [(13,20), (16,18), (20,24)]
samples = {'data': Path('.upsilon_kalman'), **dict.fromkeys(PB_PER_GEN_WEIGHT, Path('.upsilon_barrel/prefire_signal/inputs'))}
spectra = np.zeros((2, len(pt_intervals), len(center)))
for name, directory in samples.items():
    files = sorted(directory.glob(f'{name}_*of*.root'))
    print(name, len(files), flush=True)
    data = name == 'data'
    for path in files:
        with uproot.open(path, num_workers=1) as f:
            columns = ['cat','pt','y','mass']
            if not data:
                columns += ['state','matched','prefireNom','weight']
            for a in f['Events'].iterate(columns, library='np', step_size=200000):
                keep = (a['cat'] == 1) & (abs(a['y']) < 0.55)
                if not data:
                    keep &= (a['state'] == 1) & a['matched']
                for i, (lo,hi) in enumerate(pt_intervals):
                    cut = keep & (a['pt'] >= lo) & (a['pt'] < hi)
                    weight = None if data else a['weight'][cut] * a['prefireNom'][cut] * PB_PER_GEN_WEIGHT[name]
                    spectra[int(not data),i] += np.histogram(a['mass'][cut], edges, weights=weight)[0]
outdir = Path('.upsilon_dy_joint/diagnostics')
np.savez(outdir / 'mass_core_inputs.npz', spectra=spectra, edges=edges, pt=np.array(pt_intervals))
for i, region in enumerate(pt_intervals):
    obs, sig = spectra[:,i]
    # Locally affine mass transformation of the matched 1S line shape.
    # Integrate the smooth MC density across the transformed bin boundaries.
    ref = 9.46
    cdf = np.r_[0., gaussian_filter1d(sig, 1.).cumsum()] / sig.sum()
    for low,high in [(9.20,9.72), (9.24,9.68), (9.28,9.64)]:
        sl=(center>low)&(center<high)
        e=np.r_[edges[:-1][sl],edges[1:][sl][-1]]
        x=center[sl]-ref
        n=obs[sl]
        for order in (1,2):
            def prediction(par):
                shift, stretch, norm, *background = par
                mc = np.diff(np.interp((e-ref-shift)/stretch+ref, edges, cdf))*norm
                return mc+np.polynomial.polynomial.polyval(x,background)
            def res(par): return (prediction(par)-n)/np.sqrt(np.maximum(n,1))
            guess = [0.,1.,n.sum()*.9,np.quantile(n,.1),0.]+([0.] if order==2 else [])
            fit=least_squares(res,guess,x_scale='jac',bounds=([-0.03,.7,0.,0.,-np.inf]+([-np.inf] if order==2 else []),[.03,1.4,np.inf,np.inf,np.inf]+([np.inf] if order==2 else [])))
            if not fit.success: raise RuntimeError(fit.message)
            effective=np.sqrt(np.diag(np.linalg.inv(fit.jac.T @ fit.jac)))[:2]
            print('fit',region,low,high,order,round(fit.x[0]*1000,2),round(fit.x[1],4),'data-only errors',round(effective[0]*1000,2),round(effective[1],4), 'Pearson approximate',round(sum(fit.fun**2)),len(fit.fun)-len(fit.x),flush=True)
