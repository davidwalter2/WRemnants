"""Input histograms of the tag-isolation x charge-sign ABCD for the in-situ fail categories.

Runs mz_dilepton.py --insituMassStudy tags with the booking replaced: per fail category the probe axes of the
fit, the tag isolation class, coarse mll bins, the charge sign and (MC) the number of nonprompt legs and the
MC-stat fold. Usage: book_histograms.py scripts/histmakers/mz_dilepton.py <histmaker options>
"""

import runpy
import sys

import hist

from wremnants.production import insitu_mass, mcstat_folds

TAG_ISO = [0.15, 0.225, 0.3, 0.6]  # lower edges of classes 1..4, class 0 is the isolated tag
MLL = [60, 62.5, 65, 70, 105, 110, 115, 120]
NFOLDS = 4


def book(dfs, dataset, mass_axis, pass_axes, pass_cols, tags=None):
    branch, thr = tags
    if thr != TAG_ISO[0]:
        raise ValueError(f"The tag isolation classes start at {TAG_ISO[0]}, the analysis cuts at {thr}")
    integer = lambda n, name: hist.axis.Integer(0, n, name=name, underflow=False, overflow=False)
    out = []
    for name, info in dfs.items():
        if name == "nominal":
            continue
        df = info["df"]
        keep = [i for i, a in enumerate(info["axes"]) if a.name in ("eta", "pt", "recoUT_quantile", "charge")]
        axes, cols = [info["axes"][i] for i in keep], [info["cols"][i] for i in keep]
        df = df.Define(
            "tagIsoClass",
            f"auto rel = {branch}[(firstMuons || secondMuons) && !probeMuons][0]; return "
            + " + ".join(f"int(rel >= {e})" for e in TAG_ISO)
            + ";",
        )
        axes += [integer(5, "tagIso"), hist.axis.Variable(MLL, name="mll", underflow=False, overflow=False), integer(2, "sameSign")]
        cols += ["tagIsoClass", "mll", "pairSS"]
        if not dataset.is_data:
            df = df.Define("nNonprompt", "int(!tagMuons_isPrompt0) + int(!probeMuons_isPrompt0)")
            axes.append(integer(3, "nNonprompt"))
            cols.append("nNonprompt")
            df, axes, cols = mcstat_folds.add_mc_stat_fold_axis(df, axes, cols, NFOLDS)
            cols.append("nominal_weight")
        out.append(df.HistoBoost(name, axes, cols))
    return out


if __name__ == "__main__":
    insitu_mass.book = book
    sys.argv = sys.argv[1:]
    runpy.run_path(sys.argv[0], run_name="__main__")
