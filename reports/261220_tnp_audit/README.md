# UL16 postVFP WMass TnP audit · 20 December 2026

Run from this directory. The JSON, TSV and text snapshots preserve the audit inputs. To rebuild the public tables and report from those snapshots, run `python3 -B summary.py` and `python3 -B render.py`.

## Refreshing evidence

Use MIT SubMIT for lightweight orchestration and a checked compute node for cmsRun and bulk file operations. The production source trees under /work/submit/david_w/ZMass and the Ceph inputs must be mounted. The scripts assume the existing CMS proxy and lxplus wrapper. Set X509_USER_PROXY to the current valid proxy.

- Run `lx 'source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh && python3 -' < eos_audit.py > eos.jsonl`. The script uses the matching TnP roots under the shared WMass EOS area. Checks use one ROOT file per campaign and a fixed random sample of logs, with no processing of the AOD cache.
- Run `python3 -B catalog.py` from a fresh copy without catalog.json to refresh DAS. Existing snapshots resume by dataset. Run `python3 -B filters.py > filters.txt` to retrieve GEN cuts via ReqMgr2.
- Run `python3 submit_paths.py > submit_paths.txt`, then `python3 check.py` for bytag.tsv. Use a Python environment with uproot and awkward for `python schema.py > schema.txt` and `python mini_checks.py > mini_checks.json`. The private MiniAOD records come from local merge manifests. See t2.txt for the live read check.
- On a compute node with free resources run `python3 condor_cost.py > condor_cost.json` and `python3 regeneration.py > regeneration.csv`. These use local history under /work/submit/lavezzo and Ceph manifests.
- Run `bash pilot.sh SingleMuon`, `bash pilot.sh DY`, `bash pilot.sh MuOnia` and `bash mini.sh` on a checked SubMIT compute node. Each trial uses 4 threads. Scripts retain input or output event files on Ceph. They cache one input per invocation in RAM for paired tests. Use a fresh output folder when changing a configuration. Run `python -B measure.py` with uproot and awkward for pilot.json. It checks the paired event identifiers and the expected probe content.
- Pilot release is CMSSW_16_0_11 in rntuple_pr/clonetest, source 62e68cc959b7 and WMassNanoProduction 88a050fa437f. `pilot.sh` starts from the repository's makeNanoV15{Data,MC}TagAndProbe.sh scripts with the TTree option. The small independent Mini test uses standard CMSSW flat table producers. It is a timing and content test only.
- Publish report.html, inventory.csv, parents.csv, costs.csv, timing.csv and pilot.csv together to CMS/WMass/261220_tnp_audit under public_html.
