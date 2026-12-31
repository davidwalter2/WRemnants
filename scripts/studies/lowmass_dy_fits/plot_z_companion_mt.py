"""Plot measured rejection versus W-like mT through makeDataMCStackPlot.py.

Input rates from measure_z_companion_mt.py are already background-subtracted,
weighted, normalized probabilities. Pass their variances to the framework via
Weight histograms and leave the framework process colors/labels unchanged.
"""
import argparse
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
import tempfile

import h5py
import hist
import numpy as np
import pandas as pd
from wums import ioutils

from measure_z_companion_mt import CHARGES, DATA, DY
from z_companion_mass_stacks import STACK


def rate_hist(rows, value):
    edges = np.r_[rows.mt_low.values, 140.]
    # The measured upper category is >=120 GeV. Draw it out to 140 GeV.
    assert np.isinf(rows.mt_high.iloc[-1]) and rows.mt_low.iloc[-1] == 120.
    assert np.array_equal(edges[1:-1],rows.mt_high.values[:-1])
    h = hist.Hist(hist.axis.Variable(edges,name="mt",flow=False), storage=hist.storage.Weight())
    h.view().value[:] = rows[value]*100.
    h.view().variance[:] = (rows[value+"_error"]*100.)**2
    return h


def prepare(table, source, out):
    df = pd.read_csv(table)
    df = df[(df.binning == "fine") & (df.mass_window == "60_120")]
    meta = {}
    with h5py.File(source,"r") as src:
        ref = ioutils.pickle_load_h5py(src["meta_info"])
        max_dz = ref["args"].get("zCompanionMaxDz")
        for name in (DATA,DY):
            r = ioutils.pickle_load_h5py(src[name])
            # Probabilities have already been formed; there is no cross section
            # to scale by luminosity. Retain the real luminosity for the label.
            meta[name] = dict(dataset=dict(r["dataset"], xsec=None),
                              weight_sum=r["weight_sum"],event_count=r["event_count"],output={})
            if name == DATA:
                meta[name]["lumi"] = r["lumi"]
    names = {}
    for charge in CHARGES:
        for iso in ("pass","fail"):
            for sign in ("OS","SS"):
                tab = df[(df.charge==charge)&(df.isolation==iso)&(df.sign==sign)].sort_values("mt_low")
                name = f"veto_{charge}_{iso}Iso_{sign}"
                panels = {name:tab}
                if iso == "fail":
                    panels[name+"_zoom"] = tab[tab.mt_low >= 40.]
                for panel,rows in panels.items():
                    for sample,field in ((DATA,"subtracted_fail_fraction"),(DY,"dy_fail_fraction")):
                        h = rate_hist(rows,field)
                        meta[sample]["output"][panel] = ioutils.H5PickleProxy(h)
                    names[panel] = (charge,iso,sign,rows)
    ref["veto_rates_table"] = str(table.resolve())
    table_metadata = table.with_name("rates_metadata.json")
    if table_metadata.is_file():
        rate_info = json.loads(table_metadata.read_text())
        if max_dz != rate_info.get("max_abs_delta_dz_cm"):
            raise ValueError("Mass reference and veto-rate table use different Δdz cuts")
        np.testing.assert_allclose(meta[DATA]["lumi"], rate_info["luminosity_fb"])
    ref["rate_definition"] = "Data minus non-DY backgrounds and pole DY, vetoed / all eligible legs. Percent."
    with h5py.File(out,"w") as dest:
        for name,r in meta.items():
            ioutils.pickle_dump_h5py(name,r,dest)
        ioutils.pickle_dump_h5py("meta_info",ref,dest)
    return names, max_dz


def render(table, source, folder, only, public_dir=None):
    folder.mkdir(parents=True,exist_ok=True)
    if public_dir is not None:
        public_dir.mkdir(parents=True,exist_ok=True)
    measured = folder/"mz_dilepton_rejection.hdf5"
    entries, max_dz = prepare(table,source,measured)
    for name,(charge,iso,sign,tab) in entries.items():
        if only and name != only:
            continue
        q = "+" if charge=="plus" else "-"
        xlabel = rf"$m_{{\mathrm{{T}}}}^{{W\mathrm{{-like}}}}$ [GeV], $\mu^{{{q}}}$, {iso} iso, {sign}"
        if max_dz is not None:
            xlabel += "\n" + rf"$|\Delta d_z| < {max_dz:.2f}$ cm"
        label = "Vetoed Z legs [%]\n(data bkg. subtracted)"
        fv, fe = tab.subtracted_fail_fraction, tab.subtracted_fail_fraction_error
        mv, me = tab.dy_fail_fraction, tab.dy_fail_fraction_error
        # Reserve headroom for the framework legend even for signed rates with
        # large negative fluctuations after subtracting the multijet sample.
        low = min(0.,(fv-fe).min(),(mv-me).min())*100.
        high = max((fv+fe).max(),(mv+me).max())*100.
        span = high-low
        ylo = low-.06*span if low < 0. else 0.
        yhi = high+.30*span
        r, er = tab.failure_ratio, tab.failure_ratio_error
        rlo = min(.8,(r-er).min()-.05)
        rhi = max(1.2,(r+er).max()+.05)
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable,str(STACK),str(measured),"-o",tmp,"-f","plots",
                            "--hists","mt","-n",name,"--selection","none",
                            "--procFilters","Data","Zmumu","--fineGroups",
                            "--customXlabel",xlabel,"--customYlabel",label,
                            "--rlabel","(Data − bkg.) / Z MC","--cmsDecor","Internal",
                            "--logoPos","0","--legSize","16","--extraTextLoc",".04",".94",
                            "--ylim",str(ylo),str(yhi),"--rrange",str(rlo),str(rhi)],check=True)
            for ext in ("png","pdf","log"):
                [produced] = (Path(tmp)/"plots").glob("*."+ext)
                filename = name+"."+ext
                copyfile(produced,folder/filename)
                if public_dir is not None:
                    if ext == "log":
                        prefix, split, _ = produced.read_text().partition("\ngit_diff:\n")
                        if not split or "git_hash:" not in prefix:
                            raise ValueError(f"Unexpected native plot log layout for {name}")
                        brief = prefix.removesuffix("-"*80).rstrip() + "\n\n"
                        brief += "Source table: " + str(table.resolve()) + "\n"
                        if max_dz is not None:
                            brief += f"Companions must satisfy the same-pair |Δdz| < {max_dz:.2f} cm requirement.\n"
                        (public_dir/filename).write_text(brief)
                    else:
                        copyfile(produced,public_dir/filename)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rates",type=Path)
    parser.add_argument("reference",type=Path,help="Merged full-sample dilepton HDF5 for dataset metadata")
    parser.add_argument("output",type=Path)
    parser.add_argument("--only",help="Draw a single named panel")
    parser.add_argument("--public-dir", type=Path, help="Stage figures and compact provenance for the plot browser")
    args=parser.parse_args()
    render(args.rates,args.reference,args.output,args.only,args.public_dir)
