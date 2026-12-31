"""Replace interrupted histograms with counted, luminosity-normalized samples."""
import json
import sys
from pathlib import Path

import h5py
from wums import ioutils

base = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8')
reference = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261214_inSitu_topTheorySysts')
labels = ['sin2thetaZ0p23151','sin2thetaZ0p23154','sin2thetaZ0p23157']
sample_data = 'SingleMuon_2016PostVFP'


def collect(tag):
    stem, new = {'OS':('mz_dilepton','ZEW'), 'W':('mw_with_mu_eta_pt','WEW')}[tag]
    hist = base/'hist'
    output = hist/f'{stem}_{tag}_complete.hdf5'
    partial = output.with_suffix('.partial')
    targets = {'Zmumu_2016PostVFP','Ztautau_2016PostVFP'}
    if tag == 'W':
        targets.add('Zmumu10to50_2016PostVFP')
    old, = reference.glob(f'*_m1_iter2_topSysts_{tag}.hdf5')
    counts = {}
    with h5py.File(hist/f'{stem}_{tag}.hdf5') as main, h5py.File(old) as orig, \
         h5py.File(hist/f'{stem}_{new}.hdf5') as repair, h5py.File(partial,'w') as out:
        assert set(repair.keys()) == targets | {sample_data,'meta_info'}
        info = ioutils.pickle_load_h5py(main['meta_info'])
        info['refill_command'] = ioutils.pickle_load_h5py(repair['meta_info'])['command']
        info['refilled_samples'] = sorted(targets)
        info['sin2theta_labels'] = labels
        assert info['args']['mcStatFolds'] == 2
        assert ioutils.pickle_load_h5py(repair['meta_info'])['args']['mcStatFolds']==2
        for f in [main,repair]:
            lumi = ioutils.pickle_load_h5py(f[sample_data])['lumi']
            assert abs(lumi-16.809083707)<1.e-8
        ioutils.pickle_dump_h5py('meta_info',info,out)
        for key in main:
            if key=='meta_info':
                continue
            src = repair if key in targets else main
            obj = ioutils.pickle_load_h5py(src[key])
            n = obj.get('event_count')
            ref = ioutils.pickle_load_h5py(orig[key]).get('event_count') if key in orig else None
            counts[key] = dict(events=n,reference=ref,source=Path(src.filename).name)
            print(key, n, ref, flush=True)
            if key in orig:
                assert n == ref, (key,n,ref)
            else:
                assert key in ('QGToDYQTo2Mu_2016PostVFP','QGToWQToMuNu_2016PostVFP')
            if key in targets:
                h = obj['output']['nominal'].get()
                assert h.axes['mcStatFold'].size==2
            # Keep all other histograms byte-for-byte, including the in-situ gradients.
            # WUMS proxies point to the original absolute path inside each file.
            src.copy(key,out)
            for name, proxy in obj['output'].items():
                if not name.endswith('_sin2thetaWeightZ'):
                    continue
                h = proxy.get()
                assert list(h.axes['sin2theta'])[:3] == labels
                if h.axes['sin2theta'].size>3:
                    selected = h[{'sin2theta':labels}]
                    location = Path(proxy.h5group.name)
                    assert str(location).startswith('/'+key+'/')
                    ioutils.pickle_dump_h5py(location.name,selected,out[str(location.parent)],override=True)
    with h5py.File(partial) as f:
        for key in targets:
            d = ioutils.pickle_load_h5py(f[key])
            assert d['output']['nominal'].get().axes['mcStatFold'].size==2
            assert list(d['output']['nominal_sin2thetaWeightZ'].get().axes['sin2theta'])==labels
    (base/f'counts_{tag}.json').write_text(json.dumps(counts,indent=2)+'\n')
    partial.replace(output)


if __name__=='__main__':
    collect(sys.argv[1])
