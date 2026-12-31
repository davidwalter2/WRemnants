"""Measure the production low mass dimuon veto on the frozen mw background samples.

Run from the continuum-corrected mw checkout with -- followed by histmaker arguments.
The study checkout supplies the veto and the frozen file manifest supplies the inputs.
"""
import importlib.util
import json
from pathlib import Path

import hist
import narf

import run_companion_scan as scan


PRODUCTION = Path(__file__).resolve().parents[3] / "wremnants/production"
MANIFEST = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/"
                "261209_KF_companion_veto/input_manifest.json")


def main():
    # Load the production helper before the previous checkout loads its utils.hpp.
    # Both headers otherwise agree for the frozen mw production.
    narf.clingutils.Declare(f'#include "{PRODUCTION / "include/utils.hpp"}"')
    spec = importlib.util.spec_from_file_location("veto_selection", PRODUCTION / "muon_selections.py")
    selection = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(selection)

    from wremnants.production.datasets import dataset_tools

    samples = json.loads(MANIFEST.read_text())["samples"]
    catalogue = dataset_tools.getDatasets

    def frozen_inputs(**kwargs):
        datasets = catalogue(**kwargs)
        for dataset in datasets:
            dataset.filepaths = samples[dataset.name]["filepaths"]
        return datasets

    dataset_tools.getDatasets = frozen_inputs

    def book(df, dataset, axes, cols, args):
        df, results, weights = scan.nominal_and_regions(df, dataset, axes, cols, args)
        region = hist.axis.Integer(0, len(scan.REGIONS), name="region", flow=False)
        for category, invert in (("pass", False), ("fail", True)):
            selected = selection.apply_low_mass_dimuon_veto(df, invert=invert)
            for suffix, weight_cols in (("", weights), ("_raw", [])):
                results.append(selected.HistoBoost(
                    f"lowMassDimuon_{category}{suffix}", [region],
                    ["companion_region", *weight_cols], storage=hist.storage.Weight(),
                ))
        return results

    scan.main(booking=book)


if __name__ == "__main__":
    main()
