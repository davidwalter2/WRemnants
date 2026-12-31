import csv,uproot
for x in csv.DictReader(open('bytag.tsv'),delimiter='\t'):
    f=x['example']
    with uproot.open(f) as t:
        ev=t['Events']
        keys=ev.keys(recursive=False)
        print(f,ev.num_entries,len(keys))
        if x['type']=='mini':
            print(' '.join(k for k in keys if any(m in k for m in ('Muons','muons','generalTracks','lostTracks','packedPFCandidates','standAloneMuons','TrackExtra','RecHit'))))
        else:
            print(' '.join(k for k in keys if k.startswith('n') and '_' not in k or k.endswith('_pt') and 'Muon' in k))
            if x['type']=='TnP5':
                print(' '.join(k for k in keys if 'Track' in k or 'Muon' in k and ('Standalone' in k or 'Sta' in k or 'is' in k)))
