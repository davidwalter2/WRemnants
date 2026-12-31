from pathlib import Path
import csv,os,sys
ceph = Path('/ceph/submit/data/group/cms/store')
scratch = Path('/scratch/submit/cms/wmass/NanoAOD')
groups = {}
def add(prefix, base, pattern):
    for prod in sorted(base.glob(pattern)):
        groups.setdefault(prefix, []).append(prod)
for x in ['DY*/*/*','Nano*/*']:
    add("TnP5",ceph/'wmass/lowPU_TnP',x)
for x in ['SingleMuon/Nano*PostVFP*','DYJetsToMuMu_H2*13TeV*/Nano*PostVFP*','Upsilon*/Nano*PostVFP*','MuOnia/Nano*PostVFP*']:
    add('wmass',scratch,x)
    add('zmass',ceph/'group/zmass/NanoAOD',x)
for x in ['mc/RunIISummer20UL16MiniAODv2/DY*/MINIAODSIM/*','data/Run2016*/SingleMuon/MINIAOD/*']:
    add('mini',ceph,x)
if __name__=='__main__':
    with open('bytag.tsv','w') as out:
        write = csv.writer(out,delimiter='\t')
        write.writerow(['type','path','files','bytes','empty','example'])
        for tag,prods in groups.items():
            for p in prods:
                paths=sorted([pp for pp in p.rglob('*.root') if 'failed' not in pp.parts and 'log' not in pp.parts])
                sizes=[x.stat().st_size for x in paths]
                print(tag,p.parent.name,p.name,len(sizes),sum(sizes),sizes.count(0),flush=True)
                write.writerow([tag,p,len(sizes),sum(sizes),sizes.count(0),paths[0] if paths else ''])
