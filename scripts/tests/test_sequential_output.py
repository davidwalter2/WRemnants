"""Sequential event loops publish complete files and respect explicit append."""

from types import SimpleNamespace

import h5py
import pytest

from wremnants.production import histmaker_tools as tools


@pytest.fixture
def options(tmp_path, monkeypatch):
    monkeypatch.setattr(tools.output_tools, "make_meta_info_dict", lambda **kwargs: {})
    return SimpleNamespace(
        theoryCorr=[],
        maxFiles=1,
        pdfs=[],
        forceDefaultName=False,
        postfix="toy",
        outfolder=str(tmp_path),
        appendOutputFile=None,
        sequentialEventLoops=True,
    )


@pytest.mark.parametrize("previous", [True, False])
def test_interrupted_batch(tmp_path, options, previous):
    target = tmp_path / "z_maxFiles_1_toy.hdf5"
    if previous:
        target.write_bytes(b"previous production")
    with pytest.raises(RuntimeError, match="interrupted"):
        with tools.analysis_output_batches("z.hdf5", options) as save:
            save({"first": {}})
            raise RuntimeError("event loop interrupted")
    if previous:
        assert target.read_bytes() == b"previous production"
    assert list(tmp_path.iterdir()) == ([target] if previous else [])


def test_publish_once_and_explicit_append(tmp_path, options):
    target = tmp_path / "z_maxFiles_1_toy.hdf5"
    with tools.analysis_output_batches("z.hdf5", options) as save:
        save({"first": {}})
        save({"second": {}})
        assert not target.exists()
    assert options.appendOutputFile is None
    with h5py.File(target) as out:
        assert set(out) == {"first", "second", "meta_info"}
    options.appendOutputFile = str(target)
    with tools.analysis_output_batches("unused.hdf5", options) as save:
        save({"third": {}})
    with h5py.File(target) as out:
        assert set(out) == {"first", "second", "third", "meta_info"}


def test_one_shot_filename(tmp_path, options):
    options.sequentialEventLoops = False
    path = tools.write_analysis_output({"a": {}}, "z.hdf5", options, name_append=["v"])
    assert path == str(tmp_path / "z_v_maxFiles_1_toy.hdf5")
    with tools.analysis_output_batches("w.hdf5", options) as save:
        save({"b": {}})
    assert (tmp_path / "w_maxFiles_1_toy.hdf5").exists()
