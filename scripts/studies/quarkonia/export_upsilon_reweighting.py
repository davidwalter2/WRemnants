"""Build the pre-FSR weight for the dedicated single-muon-filtered Upsilon productions."""
import argparse
import ast
import hashlib
import json
from pathlib import Path


def prepare(directory, configs):
    """Read the ordered native generator settings without importing CMSSW."""
    directory.mkdir(exist_ok=True, parents=True)
    provenance = {}
    for state in (1, 2, 3):
        name = f"Y{state}S"
        config = configs / f"gen_{name}_cfg.py"
        content = config.read_bytes()
        tree = ast.parse(content)
        gen, = (node.value for node in tree.body if isinstance(node, ast.Assign)
                and ast.unparse(node.targets[0]) == 'process.generator')
        params = next(k.value for k in gen.keywords if k.arg == 'PythiaParameters')
        sections = {k.arg: [ast.literal_eval(x) for x in k.value.args] for k in params.keywords}
        settings = ["Beams:eCM = 13000."] + [line for group in sections['parameterSets'] for line in sections[group]]
        cmnd = directory / f'{name}.cmnd'
        cmnd.write_text('\n'.join(settings)+'\n')
        provenance[name] = dict(config=str(config), config_sha256=hashlib.sha256(content).hexdigest(),
                                cmnd_sha256=hashlib.sha256(cmnd.read_bytes()).hexdigest())
    (directory/'provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')


# Passed event counts from the completed 261117_UpsilonToMuMu_Y{1,2,3}S
# production, checked against the merged NanoAOD. The denominator is the
# number of submitted jobs times the number of generated events per job.
PASSED = (5742293, 2648398, 1800646)
GENERATED = (5200 * 86000, 2500 * 49000, 1800 * 22000)
PTHAT = (0, 8, 13, 20, 30, 50, 100, -1)


def angular_terms(c, phi):
    import numpy as np

    s = np.sqrt(1. - c*c)
    x = 2.*c*s*np.cos(phi)
    z = s*s*np.cos(2.*phi)
    polynomials = .75*np.stack([1.+c*c, .5*(1.-3.*c*c), x, .5*z], axis=-1)
    projectors = np.stack([np.ones_like(c), 4.-10.*c*c, 5.*x, 10.*z], axis=-1)
    return polynomials, projectors


def check_density(target):
    import numpy as np

    c, w = np.polynomial.legendre.leggauss(20)
    grid_c, grid_phi = np.meshgrid(c, np.arange(32)*2.*np.pi/32., indexing='ij')
    polynomials, projectors = angular_terms(grid_c, grid_phi)
    dual = np.einsum('cpf,cpg,c->fg', projectors, polynomials, w/64.)
    np.testing.assert_allclose(dual, np.eye(4), rtol=0, atol=5e-14)
    moments = np.einsum('fg,...g->...f', dual, target)
    np.testing.assert_allclose(moments, target, rtol=1e-11, atol=1e-10)
    ul, h0, h1, h2 = np.moveaxis(target, -1, 0)
    quad = np.zeros(ul.shape+(3, 3))
    quad[..., 0, 0], quad[..., 1, 1], quad[..., 2, 2] = .5*h2, -.5*h2, ul-1.5*h0
    quad[..., 0, 2] = quad[..., 2, 0] = h1
    minimum = .75*(ul+.5*h0+np.linalg.eigvalsh(quad)[..., 0])
    if np.any(ul <= 0) or np.any(minimum < 0):
        raise ValueError('Unfolded angular density is negative at some directions or a rate is nonpositive')
    return dict(max_moment_closure_pb=float(np.max(np.abs(moments-target))),
                minimum_density_relative_to_isotropic=(minimum/ul).min(axis=(1, 2)).tolist())


def hard_muon_control(data, state):
    """Interior of the single-muon filter, using the unfiltered Born pair.

    Boost both CS muons first transversely into the y=0 frame and then by
    the boson rapidity into the lab. With qT along +x, CS x points along qT
    and CS z is signed by the parent rapidity.
    """
    import numpy as np

    m = (9.4604, 10.0234, 10.3551)[state-1]
    p = np.sqrt(m*m/4.-0.1056583755**2)
    pt, y, c, phi = data[:, 2:6].T
    mt = np.hypot(m, pt)
    s = np.sqrt(1.-c*c)
    px = p*s*np.cos(phi)
    py = p*s*np.sin(phi)
    pz = p*c*np.copysign(1., y)
    mask = np.zeros(len(data), dtype=bool)
    for sign in (1, -1):
        qt = np.hypot(.5*pt+sign*mt/m*px, py)
        qz = (.5*mt+sign*pt/m*px)*np.sinh(y) + sign*pz*np.cosh(y)
        mask |= (qt > 28.) & (abs(qz) < np.sinh(2.25)*qt)
    return mask


def reference(directory, state, pt, absy, replicas, filtered_xsec):
    import numpy as np

    shape = (len(pt)-1, len(absy)-1)
    nbin = int(np.prod(shape))
    rows = np.zeros((len(PTHAT)-1, replicas, nbin))
    sigmas = np.zeros(rows.shape[:2])
    controls = np.zeros(rows.shape[:2])
    projector_sum = np.zeros(4)
    projector_squares = np.zeros(4)
    metadata = []
    inside = 0
    for k, lower in enumerate(PTHAT[:-1]):
        for rep in range(replicas):
            idx = state-1 + 3*k + 3*(len(PTHAT)-1)*rep
            path = directory/f'ref_{idx}.csv'
            meta = json.loads(Path(str(path)+'.json').read_text())
            if meta['pthat'] != [lower, PTHAT[k+1]] or meta['seed'] != 1240301+idx:
                raise ValueError(f'Unexpected generator stratum in {path}')
            data = np.loadtxt(path, skiprows=1, delimiter=',', ndmin=2)
            if len(data) != meta['decays'] or not np.isfinite(data).all():
                raise ValueError(f'Incomplete generator reference in {path}')
            data = data[data[:, 1] == state]
            if np.any(data[:, 6] <= 0):
                raise ValueError('Expected positive weights in Pythia bottomonium production')
            y = abs(data[:, 3])
            data = data[y < absy[-1]]
            q = np.searchsorted(pt, data[:, 2], side='right')-1
            r = np.searchsorted(absy, abs(data[:, 3]), side='right')-1
            # mz_dilepton uses sign(genWeight). Pythia occasionally produces
            # positive overweights, so convert each native stratum's cross
            # section to rates per accepted unit-weight event.
            counts = np.bincount(q*shape[1]+r, minlength=nbin)
            sigma = meta['sigma_pb']
            rows[k, rep] = sigma*counts/meta['sumw']
            sigmas[k, rep] = sigma*meta['accepted']/meta['sumw']
            controls[k, rep] = sigma*hard_muon_control(data, state).sum()/meta['sumw']
            _, projectors = angular_terms(data[:, 4], data[:, 5])
            projector_sum += projectors.sum(axis=0)
            projector_squares += (projectors**2).sum(axis=0)
            inside += len(data)
            metadata.append(meta)
    # Anchor the independently generated spectra to the absolute filtered
    # catalog rate with the measured production filter efficiency. The Pythia
    # cross section is before any forced decay or fiducial cut, hence its
    # reference for the anchor includes all pTHat>=8 production events.
    hard = sigmas[1:].mean(axis=1).sum()
    frac = rows.mean(axis=1).sum(axis=0) / hard
    anchor = filtered_xsec * GENERATED[state-1]/PASSED[state-1]
    control = controls.mean(axis=1).sum()/hard
    controls[1:] -= sigmas[1:]*control
    control_error = np.sqrt(controls.var(axis=1, ddof=1).sum()/replicas) * anchor/hard
    source = anchor*frac
    if np.any(source <= 0):
        raise ValueError(f'Empty source bins for Y{state}S')
    # Finite-MC numerator and independently integrated hard-rate fluctuations
    # are correlated: vary their ratio together within each independent replica.
    residuals = rows.copy()
    residuals[1:] -= sigmas[1:, :, None]*frac
    cov = sum(np.cov(group, rowvar=False) for group in residuals) * (anchor/hard)**2/replicas
    mean = projector_sum / inside
    stderr = np.sqrt(np.maximum(projector_squares/inside-mean**2, 0)/(inside-1))
    info = dict(filtered_catalog_xsec_pb=filtered_xsec, passed=PASSED[state-1], generated=GENERATED[state-1],
                native_hard_signweighted_cross_section_pb=float(hard), prefilter_catalog_xsec_times_BR_pb=float(anchor),
                born_muon_pt28_abseta225_gen_absy24_pb=float(control*anchor),
                born_muon_pt28_abseta225_gen_absy24_error_pb=float(control_error),
                generated_unfiltered=sum(m['accepted'] for m in metadata), decays_in_measured_domain=inside,
                seeds=[m['seed'] for m in metadata], generator_isotropy_moments=mean.tolist(),
                generator_isotropy_moment_standard_errors=stderr.tolist(),
                mean_stratum_signweighted_cross_sections_pb=sigmas.mean(axis=1).tolist(),
                cell_rates_from_pthat_below_8_fraction=(rows[0].mean(axis=0)/rows.mean(axis=1).sum(axis=0)).reshape(shape).tolist())
    return source.reshape(shape), cov, info


def export(directory, unfolded, output, replicas):
    import h5py
    import numpy as np
    from wremnants.utilities import common
    from wremnants.upsilon_reweighting import STATES

    if replicas < 2:
        raise ValueError('At least two independent generator replicas per stratum are needed')
    with h5py.File(unfolded) as fit:
        pt, absy = fit['gen_pt_edges'][:], fit['gen_absy_edges'][:]
        target = fit['helicity_pb'][:]
    if target.shape != (len(STATES), len(pt)-1, len(absy)-1, 4):
        raise ValueError('Unexpected masked-channel helicity tensor')
    diagnostics = check_density(target)
    configs = json.loads((directory/'provenance.json').read_text())
    source, covariance = [], []
    for i, sample in enumerate(STATES):
        xs = getattr(common, f'xsec_Upsilon{i+1}SToMuMuFilterPt20')
        rate, cov, info = reference(directory, i+1, pt, absy, replicas, xs)
        source.append(rate.tolist())
        covariance.append(cov)
        configs[f'Y{i+1}S'].update(info)
    cells = (len(pt)-1)*(len(absy)-1)
    block = np.zeros((3*cells, 3*cells))
    for i, cov in enumerate(covariance):
        block[i*cells:(i+1)*cells, i*cells:(i+1)*cells] = cov
    payload = dict(schema_version=1, samples=list(STATES), helicity_order=['UL', '0', '1', '2'],
                   pt_edges_GeV=[float(x) if np.isfinite(x) else None for x in pt], abs_y_edges=absy.tolist(),
                   target_helicities_pb=target.tolist(), unfiltered_source_pb=source,
                   source_covariance_pb2=block.tolist(), source_pthat_edges_GeV=[*PTHAT[:-1], None],
                   replicas_per_stratum=replicas, source_generator='CMSSW_10_6_30_patch1 Pythia 8.240, CP5, before PHOTOS',
                   source_normalization='Post-filter catalog sigma times dimuon BR divided by production filter efficiency; native pTHat>=8 cross section anchors all strata. The low-pT bin includes the pTHat<8 extrapolation.',
                   source_covariance_axes='C-order [resonance, gen pT, gen |y|]; independent generator replicas including hard-rate anchor fluctuations, conditional on catalog rates and measured filter efficiencies.',
                   unfolded_file=str(unfolded), unfolded_sha256=hashlib.sha256(unfolded.read_bytes()).hexdigest(),
                   unfolded_covariance_dataset='helicity_covariance_pb2', sources=configs, quadrature_check=diagnostics)
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(payload, separators=(',', ':'), allow_nan=False)+'\n')
    tmp.replace(output)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    q = sub.add_parser('prepare')
    q.add_argument('directory', type=Path)
    q.add_argument('configs', type=Path)
    q = sub.add_parser('export')
    q.add_argument('directory', type=Path)
    q.add_argument('unfolded', type=Path)
    q.add_argument('output', type=Path)
    q.add_argument('--replicas', type=int, default=4)
    a = p.parse_args()
    if a.command == 'prepare':
        prepare(a.directory, a.configs)
    else:
        export(a.directory, a.unfolded, a.output, a.replicas)
