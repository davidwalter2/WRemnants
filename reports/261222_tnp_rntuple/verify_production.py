"""Exercise cmsDriver argument forwarding and CRAB file generation without DBS or CMSSW."""
from pathlib import Path
import os, csv, re, subprocess, tempfile, sys, shutil, json
base=Path(sys.argv[1]).resolve()
audit=Path('/work/submit/david_w/WRemnants/reports/261220_tnp_audit/parents.csv')
names=['data_postVFP_TnP','dy_TnP_v15','muonia_postVFP_TnP','upsilon_TnP_v15']
paths=[Path('inputs')/(name+'.txt') for name in names]
ds={d['dataset'] for d in csv.DictReader(audit.open())}
with tempfile.TemporaryDirectory(dir='/tmp') as tmp:
    tmp=Path(tmp)
    work=tmp/'src/Configuration/WMassNanoProduction'
    for sub in ['configs','inputs','Templates','crab_submit','scripts']:
        (work/sub).mkdir(parents=True)
    for path in paths+[Path("Templates/submitCrabNanoV15Template")]:
        src=base/path
        shutil.copy2(src, work/path)
    for filename in ['campaign.sh','makeNanoV15DataTagAndProbe.sh','makeNanoV15MCTagAndProbe.sh','prepareCrab.py']:
        shutil.copy2(base/'scripts'/filename,work/'scripts'/filename)
    dsps=[s for path in paths for s in (work/path).read_text().splitlines() if s and not s.startswith('#') and 'M-10to50' not in s]
    assert len(dsps)==len(set(dsps))==11 and set(dsps)<=ds,dsps
    mock=tmp/'cmsDriver.py'
    mock.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys,json
args=sys.argv[1:]
cfg=Path(args[args.index('--python_filename')+1])
cfg.write_text(json.dumps(args))
""")
    mock.chmod(0o755)
    env=dict(os.environ,CMSSW_BASE=str(tmp),CMSSW_VERSION='CMSSW_16_0_11',PATH=f"{tmp}:{os.environ['PATH']}")
    def run(*args, valid=True):
        cmd=list(args)
        r=subprocess.run(cmd,env=env,cwd=work,text=True,capture_output=True)
        assert (r.returncode==0)==valid,(args,r.returncode,r.stdout,r.stderr)
        return r
    for f in (work/'scripts').glob('*.sh'): run('bash','-n',f)
    for mode in ('--tagAndProbe','--lowPtTnP'):
        for outfmt in ([],['--ttree']):
            run('scripts/prepareCrab.py','--makeConfig',mode,*outfmt,'-v','v1','-i',paths[0],paths[2])
            run('scripts/prepareCrab.py','--makeConfig',mode,*outfmt,'-v','v1','-i',paths[1],paths[3],'-m','/(DYJetsToMuMu_H2|Upsilon)')
            low='LowPt' if mode=='--lowPtTnP' else ''
            rntuple=not outfmt
            for label in ('MC','Data'):
                cfg='NanoV15'+label+low+'TagAndProbePostVFP'+('_RNTuple' if rntuple else '')+'_cfg.py'
                args=json.loads((work/'configs'/cfg).read_text())
                assert ('--rntuple_out' in args)==rntuple,args
                assert bool(low)==('customizeLowPtTnP' in str(args)),args
                assert args.count('--customise_commands')<=1,args
                assert 'PAT,NANO' in args and 'Run2_2016' in args and '--'+label.lower() in args
                assert ('nanoGenWmassCustomize' in str(args))==(label=='MC')
                assert 'customizeNANOTP' in str(args)
    configs=list((work/'configs').glob('*.py'))
    tasks=list((work/'crab_submit').glob('*.py'))
    assert len(configs)==8 and len(tasks)==44
    requests=set()
    for task in tasks:
        raw=task.read_text()
        request=re.search("requestName = '([^']+)'",raw).group(1)
        assert len(request)<=100 and request not in requests,request
        requests.add(request)
        cfg=re.search("psetName = '../configs/([^']+)'",raw).group(1)
        dataset=re.search("inputDataset = '([^']+)'",raw).group(1)
        output=re.search("outputDatasetTag = '([^']+)'",raw).group(1)
        assert (work/'configs'/cfg).is_file() and dataset in dsps
        assert ('LowPt' in task.name)==('LowPt' in cfg)==('LowPt' in output)
        assert ('RNTuple' in task.name)==('RNTuple' in cfg)==('RNTuple' in output)
    for tier in ['MINIAOD','MINIAODSIM','ALCARECO']:
        (work/'inputs/invalid.txt').write_text('/MuOnia/Run2016F-21Feb2020_UL2016-v1/'+tier+'\n')
        r=run('scripts/prepareCrab.py','--makeConfig','--lowPtTnP','-v','v1','-i','inputs/invalid.txt',valid=False)
        assert '--lowPtTnP requires AOD' in r.stderr
    for label in ('Data','MC'):
        run('scripts/makeNanoV15'+label+'TagAndProbe.sh','--lowPtTnP','file:input.root','--ttree','test','1','2016postVFP')
        args=json.loads((work/'configs/test_cfg.py').read_text())
        assert 'file:input.root' in args and '--rntuple_out' not in args and 'customizeLowPtTnP' in str(args)
    print('PASS: 11 audited AOD[AODSIM] inputs, 44 distinct CRAB files, 8 configs, data and MC, low and standard, RNTuple and TTree, local input and invalid tier guards')

# Compare unchanged script invocations across all supported campaigns.
with tempfile.TemporaryDirectory(dir='/tmp') as tmp:
    tmp = Path(tmp)
    prior = tmp / 'prior' / 'scripts'
    prior.mkdir(parents=True)
    for f in ('campaign.sh', 'makeNanoV15MCTagAndProbe.sh', 'makeNanoV15DataTagAndProbe.sh'):
        (prior / f).write_bytes(subprocess.check_output(['git','show','ec0d7c4:scripts/'+f],cwd=base))
    stub = tmp/'cmsDriver.py'
    stub.write_text("""#!/usr/bin/env python3
import json, sys
print(json.dumps(sys.argv[1:]))
""")
    stub.chmod(0o755)
    env = dict(os.environ,CMSSW_VERSION='CMSSW_16_0_11',PATH=f"{tmp}:{os.environ['PATH']}")
    comparisons = 0
    for kind in ('Data','MC'):
        for option in [[], ['--ttree'], ['--rntuple']]:
            for campaign in ('2016postVFP','2016preVFP','2017','2018','2017LowPU','2017LowPU5TeV'):
                outputs = [subprocess.check_output(
                    ['bash', str(d/f'makeNanoV15{kind}TagAndProbe.sh'), 'file:AOD.root', 'test', '2', campaign]+option,
                    env=env) for d in (prior, base/'scripts')]
                assert outputs[0] == outputs[1], outputs
                comparisons += 1
    print(comparisons,'legacy cmsDriver invocations unchanged')
