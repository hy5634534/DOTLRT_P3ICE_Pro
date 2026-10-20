"""Verify HDF reading, common cohorts and histogram evaluation end to end."""
import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path
import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from compare_tb_h import compare, load_run


def mock(path, mode, tb):
    obs = np.array([[250.,251.],[252.,253.]])
    with h5py.File(path, "w") as f:
        meta = f.create_group("meta_out");meta["nfail"] = [[0]]
        cfg = meta.create_group("run_config")
        for k, v in (("physics", mode), ("input_identity", "same_inputs")):
            cfg[k] = np.array([[ord(c)] for c in v], dtype=np.uint16)
        cfg["beam"] = [[1]];cfg["downsample"] = [[0]]
        observed = np.stack([obs+10*k for k in range(16)]);observed[12] = obs
        f["TA_MWRI_imag"] = np.stack([obs+100+10*k for k in range(10)])
        f["Long_MWRI_imag"] = [[-140.,-139.],[-140.,-139.]]
        f["Lat_MWRI_imag"] = [[20.,20.],[21.,21.]]
        f["TA_MWRI_sound"] = observed
        f["Long_MWRI_sound"] = [[-146.,-145.],[-146.,-145.]]
        f["Lat_MWRI_sound"] = [[26.,26.],[27.,27.]]
        maps = np.full((26,2,2), np.nan);maps[22] = tb
        f["TbMap"] = maps;f["TbMap_raw"] = maps
        valid = np.isfinite(maps)
        f["valid_mask"] = valid;f["valid_mask_raw"] = valid


with tempfile.TemporaryDirectory(prefix="p3_histfit_io_") as root:
    root = Path(root);obs = np.array([[250.,251.],[252.,253.]])
    files = []
    for mode, tb in (("MPH", obs[::-1, ::-1]), ("S1", obs+1), ("S3", obs)):
        p = root/f"{mode}.mat";mock(p, mode, tb);files.append(p)
    for channel in range(1,27):
        data=load_run(files[0],channel)
        expected=obs+(100+10*(channel-1) if channel<=10 else 10*(channel-11))
        if channel==23:expected=obs
        assert np.array_equal(data["obs"],expected)
        assert data["lon"][0,0]==(-140. if channel<=10 else -146.)
    for channel in (0,27):
        try:load_run(files[0],channel)
        except ValueError:pass
        else:raise AssertionError("Out-of-range channel accepted")
    with contextlib.redirect_stdout(io.StringIO()):
        report = compare(files, 23, root/"output")
    assert report["n_common"] == 4
    assert report["models"]["MPH"]["h"] == 0
    assert report["models"]["S3"]["h"] == 0
    assert report["models"]["S1"]["h"] == 0.5
    assert len(report["differences"]) == 4
    assert (root/"output"/"tb_distributions.png").is_file()
    assert json.loads((root/"output"/"metrics.json").read_text())["n_common"] == 4
    with h5py.File(files[1], "r+") as f:
        f["meta_out/run_config/beam"][...] = [[0]]
    try:
        compare(files, 23, root/"must_not_exist")
    except ValueError:
        pass
    else:
        raise AssertionError("Mismatched footprint processing was accepted")
    assert not (root/"must_not_exist").exists()
print("COMPARISON_IO_PASS: all 26 channel/geometry routes, HDF, spatial permutation, shared cohorts, metadata rejection and figures")
