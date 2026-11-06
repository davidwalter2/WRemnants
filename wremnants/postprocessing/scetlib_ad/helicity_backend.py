"""Streaming adapter for hcp1 scetlib-helicity-bundle-v1 directories.

The native implementation lives in SCETlib examples/matched_ad/helicity_cache.py.
Put that directory, SCETlib py, its build/lib and prod/scetlib_run on PYTHONPATH.
No SCETlib checkout or cache is modified by this adapter.
"""

import configparser
import gc
import importlib
import json
from pathlib import Path

import numpy as np

from .helicity_corrections import sha256


class HelicityBackend:
    # Every shard independently resolves the original runcard through SCETlib
    # and checks the complete registry, including new HQ parameters that the
    # older rabbit parameter-name registry does not yet know.
    native_anchor_check = True

    def __init__(self, conf_path, shards, threads=1):
        if threads < 1 or threads > 64:
            raise ValueError(
                "Helicity replay requires an explicit thread count in 1..64"
            )
        self.threads = threads
        self.paths = [Path(p) for p in shards]
        if not self.paths:
            raise ValueError("No helicity cache shards")
        self.manifests = []
        for path in self.paths:
            if not (path / "READY").is_file():
                raise ValueError(f"Helicity bundle is not READY: {path}")
            manifest = json.loads((path / "manifest.json").read_text())
            endpoint = manifest.get("format") == "scetlib-helicity-matched-only-v1"
            lp = manifest.get("format") == "scetlib-helicity-bundle-v2"
            if (
                manifest.get("format") != "scetlib-helicity-bundle-v1"
                and not endpoint
                and not lp
            ):
                raise ValueError(f"Unsupported helicity bundle: {path}")
            if manifest.get("components") != ([] if endpoint else [-2, *range(8)]):
                raise ValueError(
                    "Cache does not contain all nine ordered FO components"
                )
            if (
                manifest.get("raw_units") != "pb integrated over positive Y bin"
                or manifest.get("folded_factor") != 2.0
            ):
                raise ValueError("Unknown cache units or rapidity convention")
            if (
                manifest.get("angular_convention")
                != "positive-rapidity Collins-Soper; fold with beam-axis reversal"
            ):
                raise ValueError("Unknown cache angular convention")
            if not manifest.get("has_as"):
                raise ValueError("Bundle lacks required alphaS members")
            if lp and manifest.get("fo_pdf_policy") == "central-ratio-scaled":
                scope = manifest.get("central_fo_ratio_scope", "current-nuisances")
                if scope not in ("fo-parameters-only", "current-nuisances"):
                    raise ValueError("Unknown central-FO scaling scope")
                manifest["central_fo_ratio_scope"] = scope
            self.manifests.append(manifest)
        first = self.manifests[0]
        self.lp_matched = first["format"] == "scetlib-helicity-bundle-v2"
        for manifest in self.manifests[1:]:
            if (manifest["format"] == "scetlib-helicity-bundle-v2") != self.lp_matched:
                raise ValueError("Cannot mix LP v2 and ratio v1 shards")
            for key in (
                "names",
                "anchor",
                "n_eig",
                "has_as",
                "member_plan",
                "raw_units",
                "folded_factor",
                "angular_convention",
                "fo_pdf_model",
                "fo_pdf_policy",
                "central_fo_ratio_scope",
                "fo_qt_cut",
            ):
                if manifest.get(key) != first.get(key):
                    raise ValueError(f"Incompatible cache shards: {key}")
        # One component decomposition per kind of shard: matched (UL and sigma4
        # matched) or, for bins above the resummation turn-off, fixed order only
        # (SCETlib prepare_helicity_cache_v2.py --fo-only); shards of a kind agree.
        decompositions = {}
        for manifest in self.manifests:
            decomposition = (
                manifest.get("matched_components"),
                manifest.get("fo_components"),
            )
            if (
                decompositions.setdefault(bool(manifest.get("fo_only")), decomposition)
                != decomposition
            ):
                raise ValueError(
                    "Incompatible cache shards: matched_components/fo_components"
                )
            for name in ("matched.conf", "fo.conf"):
                if manifest["files_sha256"][name] != first["files_sha256"][name]:
                    raise ValueError(f"Incompatible shard configuration: {name}")
        if sha256(conf_path) != first["files_sha256"]["matched.conf"]:
            raise ValueError("--conf must be the cache bundle's matched.conf")
        self.param_names = list(first["names"])
        self.anchor = np.asarray(first["anchor"], dtype=float)
        self.rapidity_factor = 2.0
        self.bins = np.concatenate(
            [np.asarray(m["bins"], dtype=float) for m in self.manifests]
        )
        if len(np.unique(self.bins, axis=0)) != len(self.bins):
            raise ValueError("Duplicate cache cells across shards")
        try:
            self.native_module = importlib.import_module("helicity_cache")
        except ImportError as exc:
            raise ImportError(
                "Put SCETlib examples/matched_ad (hcp1), py, build/lib and prod/scetlib_run on PYTHONPATH"
            ) from exc
        self.conf = configparser.ConfigParser(inline_comment_prefixes="#")
        defaults = (
            Path(self.native_module.scetlib_setup.repo_root())
            / "prod/scetlib_run/defaults.conf"
        )
        if not self.conf.read(defaults) or not self.conf.read(conf_path):
            raise ValueError("Could not read layered SCETlib configuration")
        fo_conf = configparser.ConfigParser(inline_comment_prefixes="#")
        fo_conf.read(defaults)
        if not fo_conf.read(self.paths[0] / "fo.conf"):
            raise ValueError("Could not read FO configuration")
        self.fo_config = {
            section: dict(fo_conf[section]) for section in fo_conf.sections()
        }

    def iter_shards(self):
        for path, manifest in zip(self.paths, self.manifests):
            print(f"Loading helicity shard {path}", flush=True)
            endpoint = manifest["format"] == "scetlib-helicity-matched-only-v1"
            loader = (
                self.native_module.MatchedEndpointCache
                if endpoint
                else self.native_module.HelicityCache
            )
            native = loader(path, threads=self.threads)
            if list(native.names) != self.param_names or not np.array_equal(
                native.anchor, self.anchor
            ):
                raise ValueError("Loaded cache registry/anchor differs from manifest")
            configured_anchor = np.asarray(
                native.setup.sing.gradient_central(), dtype=float
            )
            if not np.allclose(configured_anchor, self.anchor, rtol=0.0, atol=1e-9):
                raise ValueError(
                    "Native configured anchor differs from stored cache anchor"
                )
            if not np.array_equal(native.bins, np.asarray(manifest["bins"])):
                raise ValueError("Loaded cache bins differ from manifest")
            shard = (
                _LPShard if self.lp_matched else _EndpointShard if endpoint else _Shard
            )(native, self.rapidity_factor)
            yield shard
            # Native calculation/rule buffers must be released before loading
            # the next shard, including the last evaluation's small numpy arrays.
            del shard, native
            gc.collect()


class _Shard:
    def __init__(self, native, rapidity_factor):
        self.native = native
        self.param_names = list(native.names)
        self.anchor = np.asarray(native.anchor)
        self.bins = np.asarray(native.bins)
        self.rapidity_factor = rapidity_factor
        self._last_point = self._last_value = None

    def _evaluate(self, point):
        point = np.asarray(point, dtype=float)
        if self._last_point is None or not np.array_equal(point, self._last_point):
            # The public API also forms Ai in unused empty cells. The raw
            # columns are validated on active cells by the converter.
            with np.errstate(divide="ignore", invalid="ignore"):
                result = self.native.evaluate(point, folded=False)
            if result["labels"] != [
                "sigma_UL_matched",
                "sigma_UL_FO",
                *[f"sigma_{i}" for i in range(8)],
            ]:
                raise ValueError("Unexpected native helicity column order")
            self._last_value = np.asarray(result["value"], dtype=float)
            if self._last_value.shape != (len(self.bins), 10):
                raise ValueError("Unexpected native helicity result shape")
            self._last_point = point.copy()
        return self._last_value

    def matched(self, point):
        return self._evaluate(point)[:, 0]

    def fixed_order(self, point):
        return self._evaluate(point)[:, 1:]


class _EndpointShard(_Shard):
    def matched(self, point):
        return self.native.evaluate(point, folded=False)["value"]

    def fixed_order(self, point):
        # Undefined placeholder, replaced by the required donor before ratios.
        return np.full((len(self.bins), 9), np.nan)


class _LPShard(_Shard):
    lp_matched = True

    def helicities(self, point):
        result = self.native.evaluate(point, folded=False)
        if result["labels"] != ["sigma_UL_matched", *[f"sigma_{i}" for i in range(8)]]:
            raise ValueError("Unexpected v2 helicity column order")
        values = np.asarray(result["value"], dtype=float)
        if values.shape != (len(self.bins), 9):
            raise ValueError("Unexpected v2 helicity shape")
        return values
