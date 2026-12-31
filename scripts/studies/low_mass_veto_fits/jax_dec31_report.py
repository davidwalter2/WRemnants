"""Build the public comparison from the numerical checks in jax_dec31_compare.py."""
import csv
import json
from pathlib import Path
import re
from html import escape

BASE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/261231_rabbitVerusJax")
OUT = BASE / "report"
KEYS = ["abcd_v100", "abcd_v100_wums", "plain_v100", "fold_v100",
        "sr0_v100", "sr1_v100", "sr4_v100", "sr5_v100", "tnp_params", "tnp_hist", "insitu_hist"]
NAMES = {
    "abcd_v100": "W ABCD, debiased", "abcd_v100_wums": "W ABCD, debiased + WUMS",
    "plain_v100": "W+Z ABCD", "fold_v100": "W+Z ABCD, debiased",
    "tnp_params": "Tag and probe, parameters", "tnp_hist": "Tag and probe, histograms",
    "insitu_hist": "In situ, histograms",
}


def table(cols, rows):
    body = "".join("<tr>"+"".join(f"<td>{c}</td>" for c in row)+"</tr>" for row in rows)
    header = "".join(f"<th>{col}</th>" for col in cols)
    return f"<div><table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div>"


def time_label(s):
    if s is None:
        return "—"
    m, rem = divmod(round(s), 60)
    return f"{m}m {rem:02d}s" if m else f"{rem}s"


def num(value, fmt=".3g"):
    return format(value, fmt) if value is not None else "—"


def read(name):
    return json.loads((OUT / f"jax_{name}.json").read_text())


def flatten(row, prefix=""):
    for k, v in row.items():
        if isinstance(v, dict):
            yield from flatten(v, prefix+k+"_")
        else:
            yield prefix+k, json.dumps(v) if isinstance(v, list) else v


def measurements():
    rows, timing, parity, impacts, injection, mappings = [], [], [], [], [], []
    for key in KEYS:
        r = read(key)
        rows.append(dict(flatten(r)))
        label = NAMES.get(key, r.get("model", key))
        link = f'<a href="jax_{key}.log">{label}</a>'
        tf, old = r.get("tf", {}), r.get("prev", {})
        timing.append([link, r["host"].split(".")[0], r["exit"], time_label(r["wall_s"]),
                       num(r.get("first_gpu_s"), ".1f"), num(r["gpu_GiB"], ".2f"), num(r["host_GiB"], ".2f"),
                       time_label(old.get("wall_s")), num(old.get("gpu_GiB"), ".2f"),
                       time_label(tf.get("wall_s")) if key != "fold_v100" else "H200 only"])
        if r["exit"]:
            continue
        if tf:
            parity.append([label, r["parameters"], num(r["edm"]), num(r["sigma_MeV"], ".5f"),
                           *[num(tf[k]) for k in ["abs_mass_MeV", "abs_sigma_MeV", "abs_reduced_nll",
                                                  "max_standardized_delta","max_relative_sigma_change"]]])
            if "impacts" in r:
                data = r["impacts"]
                missing = sum(len(v["missing"])+len(v["extra"]) for v in data.values())
                impacts.append([label, *[num(r["split"][k][1], ".5f") for k in ["stat","binByBinStat"]],
                                *[num(data[k]["max_diff_MeV"]) for k in
                                  ["impacts","impacts_grouped","global_impacts","global_impacts_grouped"]], missing])
        else:
            injection.append([label, f'{r["matched"]} / {r["tf_parameters"]}', num(r["injection"], ".9g"),
                              num(r["nll"]), num(r["max_standardized_delta"]), num(r["max_relative_sigma_change"])])
            if key.endswith("hist"):
                obs = read(key+"_maps")
                for stage, groups in obs["metrics"].items():
                    fields = [groups.get(k, {}) for k in ("values", "errors", "individual", "grouped")]
                    mappings.append([f'<a href="jax_{key}_maps.json">{label}</a>', stage,
                        len(obs["axes"]), fields[0].get("entries",0),
                        *[num(v.get("max_rel")) for v in fields[:2]],
                        *[num(v.get("max_abs_over_tf_error")) for v in fields[2:]],
                        sum(v.get("nonfinite", 0) for v in fields)])
    with (OUT/"measurements.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
    return dict(
        time=table(["Fit and log","Host","Exit","JAX","First GPU (s)","GPU GiB","RAM GiB",
                    "Dec 29 JAX","Dec 29 GPU GiB","TF V100"], timing),
        w=table(["Fit","Parameters","EDM","σ W (MeV)","|Δ W| (MeV)","|Δ σ W| (MeV)","|Δ NLL|",
                 "Max |Δ x| / σ","Max |Δ σ / σ|"], parity),
        impacts=table(["Fit","stat","binByBinStat","Traditional","Grouped","Global","Global grouped",
                       "Unmatched labels"], impacts),
        asimov=table(["Asimov test","Matched","Injected −2.6","Reduced NLL","Max |Δ x| / σ",
                      "Max |Δ σ / σ|"], injection),
        maps=table(["Comparison","Stage","Mappings","Bins","Max rel. value","Max rel. error",
                    "Individual / σ","Grouped / σ","Nonfinite"], mappings) if mappings else "")


def render():
    sections = measurements()
    for subdir, target, comparison in (
        ("cpucheck/pinned82", "toy.log", "comparison.log"),
        ("chi2/submit82", "histograms.log", "covariance_check.log"),
    ):
        path = BASE/subdir
        lines = ["WMass container v72, JAX b8d23b9, TensorFlow reference c4a2b2e, WUMS 9387746"]
        for engine in ("tf", "jax"):
            for log in sorted((path/engine).glob("*/run.log")):
                lines.extend(["", log.read_text().splitlines()[0],
                              "Exit code " + (log.parent/"exit").read_text().strip()])
        lines.extend(["", (path/comparison).read_text()])
        (OUT/target).write_text("\n".join(lines))
    suite = (BASE/"pytest.log").read_text()
    summary = re.search(r"^.*\b\d+ passed\b.*$", suite, flags=re.M)
    if not summary:
        sections["pytest"] = "Full upstream test suite in progress"
    else:
        (OUT/"pytest.log").write_text(
            "JAX b8d23b9, CPU, WMass container v72\nsource setup.sh\n"
            "python3 -B -m pytest -p no:cacheprovider -q tests\n" + suite)
        result = escape(summary[0].split(" in ")[0].strip("= "))
        sections["pytest"] = f'<a href="pytest.log">Upstream tests ({result})</a>'
    text = (Path(__file__).with_name("jax_dec31_report.html")).read_text()
    for name, content in sections.items():
        text = text.replace("{{"+name+"}}", content)
    assert "{{" not in text
    (OUT/"report.html").write_text(text)


if __name__ == "__main__":
    render()
