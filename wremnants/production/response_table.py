"""Tabulated muon momentum response (format version 1) and its C++ helper.

The table describes, for a generated muon of class cls, pT, eta and charge, the
distribution of q = (q/p)_reco / (q/p)_gen and the change of that distribution
under a resolution variation. The `.npz` file contains

  version    1
  cls_names  [NCLS] class names
  pt_nodes   [NPT] generated-pT nodes in GeV (linear interpolation, clamped)
  eta_edges  [NETA+1] generated-eta bin edges (nearest bin, clamped)
  charges    [-1, +1]
  q_grid     [NQ] uniform grid in q (linear interpolation)
  table      float32 [NCLS, NPT, NETA, 2, NQ, 5], last axis (F, f, fp, g, Gv); version 2:
             [..., 6], last axis (F, f, fp, g, Gv, fpp) with fpp = f''

with F the CDF of q, f = F', fp = f', g such that the resolution-variation
weight of a muon is 1 + Delta g(q)/f(q) (Delta = change of the relative sigma^2
of the curvature, as in wrem::SmearingUncertaintyHelperParametrized), and Gv
the integral of g from the lower end of the q grid. See
wremnants/production/include/response_table_helpers.hpp for the evaluation.
"""

import numpy as np
import ROOT

import narf.clingutils

narf.clingutils.Declare('#include "response_table_helpers.hpp"')

TABLE_VERSION = 1
TABLE_FIELDS = ("F", "f", "fp", "g", "Gv")
# version 2 adds fpp = f'' as a sixth column; columns 0-4 keep their meaning
TABLE_FIELDS_V2 = (*TABLE_FIELDS, "fpp")


def write_response_table(path, cls_names, pt_nodes, eta_edges, q_grid, table, **extra):
    """Write a response table in the shared format (uncompressed, fast to load)."""
    table = np.asarray(table, dtype=np.float32)
    nval = table.shape[-1]
    if nval not in (5, 6):
        raise ValueError("the table needs 5 (version 1) or 6 (version 2) columns")
    shape = (len(cls_names), len(pt_nodes), len(eta_edges) - 1, 2, len(q_grid), nval)
    if table.shape != shape:
        raise ValueError(f"table shape {table.shape} does not match {shape}")
    np.savez(
        path,
        version=np.int64(1 if nval == 5 else 2),
        cls_names=np.asarray(cls_names),
        pt_nodes=np.asarray(pt_nodes, dtype=np.float64),
        eta_edges=np.asarray(eta_edges, dtype=np.float64),
        charges=np.asarray([-1, 1], dtype=np.int64),
        q_grid=np.asarray(q_grid, dtype=np.float64),
        table=table,
        **extra,
    )


def load_response_table(path):
    """Read a response table and check the format."""
    with np.load(path, allow_pickle=False) as f:
        content = {k: f[k] for k in f.files}
    version = int(content["version"])
    nval = {1: 5, 2: 6}.get(version)
    if nval is None:
        raise ValueError(f"unsupported response table version {version}")
    if content["table"].shape[-1] != nval:
        raise ValueError(
            f"response table version {version} needs {nval} columns, found {content['table'].shape[-1]}"
        )
    if list(content["charges"]) != [-1, 1]:
        raise ValueError("response table charges must be [-1, +1]")
    q = content["q_grid"]
    dq = np.diff(q)
    if not np.allclose(dq, dq[0], rtol=1e-6, atol=0.0):
        raise ValueError("response table q grid must be uniform")
    return content


def make_response_table_helper(path, clamp=False):
    """C++ wrem::ResponseTableHelper for the table in `path` (the table is copied once).

    Outside the generated-pT node range and the generated-eta edges muons get no weight,
    unless clamp = True (nearest node / bin)."""
    content = load_response_table(path)
    q = content["q_grid"]
    table = np.ascontiguousarray(content["table"], dtype=np.float32).ravel()
    helper = ROOT.wrem.ResponseTableHelper(
        ROOT.VecOps.AsRVec(table),
        ROOT.VecOps.AsRVec(np.ascontiguousarray(content["pt_nodes"], dtype=np.float64)),
        ROOT.VecOps.AsRVec(
            np.ascontiguousarray(content["eta_edges"], dtype=np.float64)
        ),
        float(q[0]),
        float((q[-1] - q[0]) / (len(q) - 1)),
        int(len(q)),
        int(len(content["cls_names"])),
        int(content["table"].shape[-1]),
        bool(clamp),
    )
    helper.cls_names = [str(c) for c in content["cls_names"]]
    helper.has_fpp = content["table"].shape[-1] == 6
    return helper
