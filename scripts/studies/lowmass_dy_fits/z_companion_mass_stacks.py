"""Render the eight charge-separated mass spectra with the WRemnants stack CLI."""
import argparse
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
import tempfile

import h5py
from wums import ioutils

STACK = Path(__file__).resolve().parents[2] / "plotting" / "makeDataMCStackPlot.py"


def plot_stacks(source, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    with h5py.File(source) as f:
        max_dz = ioutils.pickle_load_h5py(f["meta_info"])["args"].get("zCompanionMaxDz")
    for charge, symbol in (("plus","+"), ("minus","-")):
        for decision, fail in (("pass",0), ("fail",1)):
            for obs in ("zmass", "pairmass"):
                name = f"zcomp_{charge}_{decision}_{obs}"
                axis = "mass" if obs == "zmass" else "pairMass"
                mass = r"m(\mu^+,\mu^-)" if obs == "zmass" else r"\min m(\mu_{\rm test},\mu_{\rm KF})"
                xlabel = rf"${mass}$ [GeV], $\mu^{symbol}$ {decision}"
                if max_dz is not None:
                    xlabel += "\n" + rf"$|\Delta d_z| < {max_dz:.2f}$ cm"
                with tempfile.TemporaryDirectory() as tmp:
                    args = [sys.executable, str(STACK), str(source), "-o", tmp, "-f", "plots",
                            "--hists",axis, "-n",f"zcomp_{charge}_{obs}", "--selection",f"failVeto={fail}",
                            "--customXlabel",xlabel,"--excludeProcs","--cmsDecor","Internal",
                            "--logoPos","0","--legSize","16","--extraTextLoc","0.04","0.94",
                            "--yscale", "8" if obs == "zmass" else "1.45"]
                    if obs == "zmass":
                        args += ["--logy","--legCols","1"]
                        if fail:
                            args += ["--rebin","2"]
                    elif fail:
                        args += ["--xlim","0","12"]
                    else:
                        args += ["--xlim","12","60","--rebin","4"]
                    if obs == "zmass" and not fail:
                        args += ["--rrange","0.85","1.15"]
                    else:
                        args += ["--rrange","0","2"]
                    subprocess.run(args,check=True)
                    for ext in ("log","pdf","png"):
                        (result,) = (Path(tmp)/"plots").glob(f"*.{ext}")
                        copyfile(result, outdir / f"{name}.{ext}")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--outdir",type=Path,required=True)
    args=p.parse_args()
    plot_stacks(args.input, args.outdir)
