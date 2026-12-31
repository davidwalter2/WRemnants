"""Fit conditional fine-mass spectra for the standard Kalman dimuon response in the Υ unfolding."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.special import xlogy

from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT

Y_EDGES = np.array([0., .55, 1.25, 2.4])
PT_EDGES = np.array([13., 20., 32., np.inf])
MASS_EDGES = np.linspace(8.8, 10.8, 1001)
POLES = np.array([9.46030, 10.02326, 10.3552])
N_BLOCKS = 12
PRIMARY = (9.20, 9.72)
NARROW = (9.24, 9.68)
EXCITED = (9.80, 10.68)


def event_hash(event, run, lumi):
    """Use the low bit to split both data and MC. All operations wrap at 64 bits."""
    key = event.astype(np.uint64) ^ (run.astype(np.uint64) << np.uint64(32)) ^ lumi.astype(np.uint64)
    z = key + np.uint64(0x9e3779b97f4a7c15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    return z ^ (z >> np.uint64(31))


def collect(data_dir, mc_dir, output):
    # Every physical data event goes to exactly one partition. Within each MC
    # half, disjoint deterministic blocks give the template-statistics jackknife.
    shape = (2, N_BLOCKS, 4, 3, 3, 1000)
    spectra = np.zeros(shape)
    files = {}
    track_quality = set()
    for name in ['data', *PB_PER_GEN_WEIGHT]:
        data = name == 'data'
        paths = sorted((data_dir if data else mc_dir).glob(f'{name}_*of*.root'))
        if not paths or len(paths) != int(paths[0].stem.split('of')[-1]):
            raise ValueError(f'Incomplete compact sample {name}')
        files[name] = [str(path) for path in paths]
        print('Reading', name, len(paths), flush=True)
        columns = ['cat', 'pt', 'y', 'mass', 'run', 'luminosityBlock', 'event']
        if not data:
            columns += ['state', 'matched', 'weight', 'prefireNom']
        for path in paths:
            with uproot.open(path, num_workers=1) as f:
                meta = json.loads(str(f['metadata']))
                track_quality.add(bool(meta.get('require_high_purity', False)))
                for a in f['Events'].iterate(columns, library='np', step_size=140000):
                    y = np.abs(a['y'])
                    keep = (((a['cat'] == 1) & (y < 1.25)) | ((a['cat'] == 2) & (y >= 1.25) & (y < 2.4)))
                    keep &= (a['pt'] >= PT_EDGES[0]) & (a['mass'] >= MASS_EDGES[0]) & (a['mass'] < MASS_EDGES[-1])
                    if not data:
                        keep &= a['matched'] & (a['state'] >= 1) & (a['state'] <= 3)
                    key = event_hash(a['event'][keep], a['run'][keep], a['luminosityBlock'][keep])
                    indices = ((key % 2).astype(int), ((key >> np.uint64(1)) % N_BLOCKS).astype(int),
                               np.zeros(keep.sum(), dtype=int) if data else a['state'][keep],
                               np.searchsorted(Y_EDGES, y[keep], side='right') - 1,
                               np.searchsorted(PT_EDGES, a['pt'][keep], side='right') - 1,
                               np.searchsorted(MASS_EDGES, a['mass'][keep], side='right') - 1)
                    weight = None if data else a['weight'][keep] * a['prefireNom'][keep] * PB_PER_GEN_WEIGHT[name]
                    np.add.at(spectra.ravel(), np.ravel_multi_index(indices, shape), 1 if data else weight)
    output.parent.mkdir(parents=True, exist_ok=True)
    if len(track_quality) != 1:
        raise ValueError('Inconsistent high-purity requirement across input samples')
    np.savez_compressed(output, spectra=spectra, files=json.dumps(files), mass_edges=MASS_EDGES,
                        require_high_purity=track_quality.pop())


def fit_shape(data, samples, states, window, degree=1, fixed=None, separate=False):
    """Conditional likelihood of the 4 MeV subdivisions of each coarse mass bin.

    Integrating smooth MC CDFs through the inverse mass transformation retains
    both narrow peaks and their asymmetric tails. Signal normalizations relative
    to the first state and a positive Bernstein continuum are free.
    """
    low, high = np.searchsorted(MASS_EDGES, np.array(window) - 1e-7)
    if (high - low) % 2:
        raise ValueError('Fit windows must align with 4 MeV bins')
    edges = MASS_EDGES[low:high + 1:2]
    x = ((edges[:-1] + edges[1:]) / 2 - edges[0]) / (edges[-1] - edges[0])
    bkg = np.array([1-x, x] if degree == 1 else [(1-x)**2, 2*x*(1-x), x**2])
    n = data[low:high].reshape(-1, 2).sum(axis=1)
    coarse = (np.arange(low, high, 2) // 100).astype(int)
    _, groups = np.unique(coarse, return_inverse=True)
    group_counts = np.bincount(groups, weights=n)
    templates = []
    for h in samples:
        if h.sum() <= 0:
            raise ValueError('Empty signal template in calibration region')
        cdf = np.r_[0., gaussian_filter1d(h, 1., mode='reflect').cumsum() / h.sum()]
        templates.append(PchipInterpolator(MASS_EDGES, cdf))
    nbgpar = len(states) - 1 + degree + 1
    nshapes = (len(states) if separate else 1) if fixed is None else 0
    init = np.r_[np.full(len(states) - 1, -.5), np.full(degree + 1, -1.), np.tile([0., 1.], nshapes)]
    bounds = (np.r_[np.full(nbgpar, -16.), np.tile([-5., .68], nshapes)],
              np.r_[np.full(nbgpar, 8.), np.tile([5., 1.50], nshapes)])

    def model_and_derivatives(p):
        bg = np.exp(p[len(states)-1:nbgpar])[:, None] * bkg * np.diff(edges)
        mu = bg.sum(axis=0)
        deriv = np.zeros((len(p), len(n)))
        deriv[len(states)-1:nbgpar] = bg
        for i, (state_id, cdf) in enumerate(zip(states, templates)):
            index = nbgpar + (2*i if separate else 0)
            if fixed is None:
                shift, width = p[index] * .001, p[index+1]
            else:
                shift, width = fixed
            pole = POLES[state_id-1]
            t = pole + (edges-pole*(1+shift)) / width
            amp = 1. if i == 0 else np.exp(p[i-1])
            inside = (t >= MASS_EDGES[0]) & (t <= MASS_EDGES[-1])
            clipped = np.clip(t, MASS_EDGES[0], MASS_EDGES[-1])
            contribution = amp * np.diff(cdf(clipped))
            mu += contribution
            if i:
                deriv[i-1] = contribution
            if fixed is None:
                density = cdf.derivative()(clipped) * inside
                deriv[index] += amp * np.diff(-.001*pole*density/width)
                deriv[index+1] += amp * np.diff(-(t-pole)*density/width)
        raw_sums = np.bincount(groups, weights=mu)[groups]
        ratio = group_counts[groups] / raw_sums
        pred = mu * ratio
        for i, row in enumerate(deriv):
            slope = np.bincount(groups, weights=row)[groups] / raw_sums
            deriv[i] = ratio * (row - mu*slope)
        return pred, deriv.T

    def residual(p):
        pred, _ = model_and_derivatives(p)
        dev = 2*(pred - n + xlogy(n, n/np.maximum(pred, 1e-200)))
        return np.sign(pred-n)*np.sqrt(np.maximum(dev, 0))

    def jac(p):
        pred, d = model_and_derivatives(p)
        r = residual(p)
        numer = 1 - n/np.maximum(pred, 1e-200)
        factor = (1/np.sqrt(np.maximum(pred, 1e-200)))
        np.divide(numer, r, out=factor, where=np.abs(r) > 1e-5)
        return factor[:,None] * d

    result = least_squares(residual, init, bounds=bounds, jac=jac, x_scale='jac', max_nfev=250,
                           ftol=1e-9, xtol=1e-9)
    if not result.success:
        raise RuntimeError(result.message)
    p = result.x
    pred, derivatives = model_and_derivatives(p)
    # Conditional multinomial Fisher information after profiling the composition.
    info = (derivatives.T / np.maximum(pred, 1e-100)) @ derivatives
    fitres = dict(deviance=float(np.sum(result.fun**2)), ndof=len(n)-len(group_counts)-len(p),
                  events=int(n.sum()), window_GeV=list(window), continuum_degree=degree)
    if nshapes:
        # Profile linear-degenerate/vanishing continuum coefficients via the Schur
        # complement. Scale/width should be identifiable even with a flat continuum.
        ss = info[nbgpar:, nbgpar:]
        sn = info[nbgpar:, :nbgpar]
        marginal = ss - sn @ np.linalg.pinv(info[:nbgpar,:nbgpar], rcond=1e-10) @ sn.T
        np.linalg.cholesky(marginal)
        units = np.tile([.001,1.], nshapes)
        cov = np.linalg.inv(marginal)*np.outer(units,units)
        values = (p[nbgpar:]*units).reshape(nshapes,2)
        if np.any(np.abs(p[nbgpar::2]) > 4.98) or np.any((values[:,1]<.681) | (values[:,1]>1.499)):
            fitres['shape_at_bound'] = True
        fitres['parameters'] = values.tolist()
        fitres['data_stat_covariance'] = cov.tolist()
    return fitres


def fit_cell(hist):
    # (fold, MC block, state, fine mass); state 0 is observed data.
    train, valid = hist.sum(axis=1)
    def core(rows, sample, window=PRIMARY, degree=1, fixed=None):
        return fit_shape(rows[0], [sample], [1], window, degree, fixed=fixed)
    central = core(train,train[1])
    params = np.array(central['parameters'][0])
    alt_window = core(train,train[1],NARROW)
    alt_bkg = core(train,train[1],degree=2)
    leaves = [core(train, train[1] - block[1])['parameters'][0] for block in hist[0]]
    jack = np.array(leaves)
    deviation = jack - jack.mean(axis=0)
    jack_cov = deviation.T @ deviation * (N_BLOCKS-1)/N_BLOCKS
    def excited(rows, fixed=None):
        return fit_shape(rows[0], rows[2:4], [2,3], EXCITED, 1, fixed=fixed, separate=fixed is None)
    checks = {}
    for name, fixed in [('nominal',[0,1]), ('calibrated',params), ('refitted',None)]:
        checks[name] = dict(core_1S=core(valid,valid[1],fixed=fixed),
                            excited_2S_3S=excited(valid,fixed=fixed))
    # Independent finite-MC error on the held-out shape reference, including
    # 2S--3S overlap. This diagnostic covariance is separate from the payload.
    independent = []
    for block in hist[1]:
        reference = valid.copy()
        reference[1:] -= block[1:]
        c1 = core(valid,reference[1])['parameters']
        c23 = excited(reference)['parameters']
        independent.append(np.ravel(c1 + c23))
    jack = np.array(independent)
    centered = jack - jack.mean(axis=0)
    checks['mc_jackknife_covariance'] = (centered.T @ centered * (N_BLOCKS-1)/N_BLOCKS).tolist()
    return dict(train_1S=central, train_narrow=alt_window, train_quadratic=alt_bkg,
                train_excited=excited(train), mc_jackknife_covariance=jack_cov.tolist(),
                holdout=checks)


def add_transfer_directions(payload):
    central = np.asarray(payload["parameters"])
    payload["resonance_transfer_directions"] = {}
    for i, state in enumerate((2, 3)):
        alternative = np.array([c["train_excited"]["parameters"][i] for c in payload["cells"]])
        delta = alternative.reshape(central.shape) - central
        payload["resonance_transfer_directions"][f"kalmanMassTransferY{state}S"] = {
            "state": state, "delta": delta.tolist(),
        }
    payload["method"]["resonance_transfer"] = (
        "One independent Gaussian direction per excited state. The signed one-sigma change in each "
        "Y and pT cell is the excited-state training-half refit minus the common 1S calibration. "
        "Its two endpoints are symmetric about the common central value. These directions act on "
        "the indicated state alone and supplement the 18-dimensional common covariance. The decision "
        "to include resonance transfer followed the holdout check; its direction and amplitude use only training data."
    )


def derive(input_path, output):
    with np.load(input_path) as source:
        counts=source['spectra']
        np.testing.assert_array_equal(source['mass_edges'],MASS_EDGES)
        files=json.loads(str(source['files']))
        require_high_purity = bool(source['require_high_purity']) if 'require_high_purity' in source else False
    cells=[]
    for iy in range(3):
        for ip in range(3):
            rec=fit_cell(counts[:,:,:,iy,ip,:])
            cells.append(rec)
            print(iy,ip,rec['train_1S']['parameters'][0], flush=True)
    parameters=np.array([c['train_1S']['parameters'][0] for c in cells])
    data_cov=np.zeros((18,18))
    mc_cov=np.zeros_like(data_cov)
    for i,c in enumerate(cells):
        rows=slice(2*i,2*i+2)
        data_cov[rows,rows]=c['train_1S']['data_stat_covariance']
        mc_cov[rows,rows]=c['mc_jackknife_covariance']
    alternatives={name:(np.array([c[key]['parameters'][0] for c in cells])-parameters).ravel()
                  for name,key in [('fit_window','train_narrow'),('continuum_order','train_quadratic')]}
    model_cov=sum(np.outer(v,v) for v in alternatives.values())
    total=data_cov+mc_cov+model_cov
    np.linalg.cholesky(total)
    payload=dict(version=1,abs_y_edges=Y_EDGES.tolist(),pt_edges_GeV=[13.,20.,32.,None],
                 pole_masses_GeV=POLES.tolist(),parameter_order=['fractional_shift','width_ratio'],
                 parameters=parameters.reshape(3,3,2).tolist(),covariance=total.tolist(),
                 covariance_components=dict(data_stat=data_cov.tolist(),signal_mc_stat=mc_cov.tolist(),
                                            continuum_and_window=model_cov.tolist()),
                 model_variation_directions={k:v.tolist() for k,v in alternatives.items()},
                 cells=cells,
                 inputs=dict(files=files,sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
                             require_high_purity=require_high_purity,
                             training_events=int(counts[0,:,0].sum()), validation_events=int(counts[1,:,0].sum())),
                 method=dict(reference='Standard Kalman mumu in the '
                              + ('highPurity' if require_high_purity else 'pre-highPurity')
                              + ' MuOnia 2016 post-VFP unfolding.',
                             mass_morph='m_corrected = M_pole*(1+fractional_shift) + width_ratio*(m_reco−M_pole).',
                             domain='Matched Υ signals only. The parameters describe the dimuon mass response.',
                             training='1S peak in 4 MeV data bins, matched 1S MC. Train and test use disjoint halves of data and MC selected by event_hash.',
                             conditioning='Fine mass likelihood conditions on the total in each reco 200 MeV mass interval within each Y and pT calibration cell. Other angle/pT subdivisions of the unfolding are pooled.',
                             uncertainty='Conditional Poisson Fisher covariance with continuum profiling, 12-block MC delete-one jackknife, and the outer product of each signed coherent alternate-window and alternate-background shift.',
                             validation='The other half of the data and MC tests 1S and the overlapping 2S/3S shapes. Relative excited-state yields and the continuum float in all tests. Validation deviances exclude finite template statistics and calibration nuisance penalties.'))
    add_transfer_directions(payload)
    output.parent.mkdir(parents=True,exist_ok=True)
    tmp=output.with_suffix('.tmp')
    tmp.write_text(json.dumps(payload,indent=2,allow_nan=False)+'\n')
    tmp.replace(output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    p=parser.add_subparsers(dest='step',required=True)
    read=p.add_parser('collect')
    read.add_argument('--data',type=Path,default=Path('.upsilon_kalman'))
    read.add_argument('--mc',type=Path,default=Path('.upsilon_barrel/prefire_signal/inputs'))
    default=Path('.upsilon_dy_joint/calibration')
    read.add_argument('--output',type=Path,default=default/'fine_mass_inputs.npz')
    fit=p.add_parser('fit')
    fit.add_argument('--input',type=Path,default=default/'fine_mass_inputs.npz')
    fit.add_argument('--output',type=Path,default=default/'kalman_mass_response.json')
    args=parser.parse_args()
    if args.step=='collect':
        collect(args.data,args.mc,args.output)
    else:
        derive(args.input,args.output)


if __name__=='__main__':
    main()
