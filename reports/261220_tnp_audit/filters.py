"""Recover official GEN thresholds for the UL16 postVFP EvtGen samples."""
import json, subprocess, os, re
from catalog import das, datasets

proxy = os.environ["X509_USER_PROXY"]
def get(path):
    return subprocess.check_output(["curl","-fsS","--retry","2","--capath","/etc/grid-security/certificates","--cert",proxy,"--key",proxy,"https://cmsweb.cern.ch"+path],text=True)

for ds in datasets():
    if ds.startswith(("/Upsilon","/YnS")) and ds.endswith("/AODSIM"):
        print(ds,flush=True)
        jobs = json.loads(subprocess.check_output([das,"-query","config dataset="+ds,"-json"]))
        for job in jobs[:1]:
            name=job["config"][0]["name"].strip()
            info=json.loads(get("/reqmgr2/data/request?name="+name))["result"][0][name]
            step=info.get("Step1", info.get("Task1",{}))
            key=step.get("ConfigCacheID")
            print(name,key,flush=True)
            if not key:
                continue
            gen=get("/couchdb/reqmgr_config_cache/"+key+"/configFile")
            for part in re.findall(r'process\.\w+ = cms.EDFilter\([^\n]+.*?\n\)',gen,flags=re.DOTALL):
                print(part[:1000])
