#!/usr/bin/env python3
"""Exercise the real references/maps/writer/loader with an explicitly mock cache."""

import argparse
import configparser
import importlib.util
import json
import pathlib
from types import SimpleNamespace

import numpy as np

from wremnants.postprocessing.scetlib_ad import lambda_central
from wremnants.utilities.io_tools import input_tools


def import_file(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", type=pathlib.Path, required=True)
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--lp-v2", action="store_true")
    options = parser.parse_args()
    root = pathlib.Path(__file__).resolve().parents[2]
    converter = import_file(
        "converter", root / "scripts/corrections/cache_to_theorycorr.py"
    )
    validator = import_file(
        "validator", root / "scripts/tests/validate_cache_helicity.py"
    )
    options.output.mkdir(parents=True, exist_ok=True)
    conf_path = options.output / "mock.conf"
    conf_path.write_text(
        "[QCD]\npdf_set=CT18ZNNLO\nalphas_mu0=.118\n[Nonperturbative]\nlambda2=0.\n"
    )
    conf = configparser.ConfigParser()
    conf.read(conf_path)
    summary = []
    for family, process, label in [
        ("mumu", "Zmumu", "Z"),
        ("tautau", "Ztautau", "Ztautau"),
    ]:
        stem = options.references / f"minnlo_dy_helicity_ref_binB_2016PostVFP_{family}"
        reference = input_tools.read_mu_hist_combine_tau(
            str(stem) + ".hdf5",
            process,
            "nominal_gen",
            eras=["13TeVGen"],
            combine_with_tau=False,
        )
        edges = [reference.axes[n].edges for n in ["massVgen", "absYVgen", "ptVgen"]]
        bins = np.array(
            [
                [m0, m1, y0, y1, t0, t1]
                for m0, m1 in zip(edges[0][:-1], edges[0][1:])
                if m0 >= 10
                for y0, y1 in zip(edges[1][:-1], edges[1][1:])
                for t0, t1 in zip(edges[2][:-1], edges[2][1:])
            ]
        )

        class Mock:
            param_names = ["alphas", "pdf_eig0", "pdf_eig1"]
            anchor = np.array([0.118, 0.0, 0.0])
            rapidity_factor = 2.0
            lp_matched = options.lp_v2

            def helicities(self, p):
                return self.matched(p)[:, None] * self.fixed_order(p)

            def matched(self, p):
                return (
                    np.ones(len(self.bins))
                    * (1 + p[1] * 0.02 + p[2] * 0.01)
                    * (p[0] / 0.118)
                )

            def fixed_order(self, p):
                v = np.zeros((len(self.bins), 9))
                v[:, 0] = 1.0
                v[:, 1] = 0.2 + p[1] * 0.01
                v[:, 5] = 0.1 + p[2] * 0.01
                return v

        backend = Mock()
        backend.bins = bins
        backend.conf = conf
        args = SimpleNamespace(
            groups=pathlib.Path(str(stem) + "_groups_v2.npz"),
            eras=["13TeVGen"],
            minnloh="nominal_gen",
            sample_family=family,
            minnlo=pathlib.Path(str(stem) + ".hdf5"),
            conf=conf_path,
            cache=options.output / "mock-cache",
            cache_shards=[],
            threads=1,
            np_lambda=[],
            nominal_name="mockHelicity",
            central_only=True,
            pdfvars_name="mockHelicity_pdfvars",
            pdfas_name="mockHelicity_pdfas",
            pdf=None,
            allow_partial_cache=True,
            outpath=options.output / "TheoryCorrections",
        )
        assert converter.helicity_main(args, backend=backend) == 0
        for generator in [args.nominal_name, args.pdfvars_name, args.pdfas_name]:
            path = args.outpath / f"{generator}_Corr{label}.pkl.lz4"
            result = validator.closure(path, label, generator)
            summary.append(result)
        recorded = lambda_central.build_corr_config_meta(
            [args.nominal_name], data_dir=str(options.output)
        )
        assert recorded[label]["config"]["QCD"]["alphas_mu0"] == ".118"
    (options.output / "mock_closure.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(json.dumps(summary, indent=2))
