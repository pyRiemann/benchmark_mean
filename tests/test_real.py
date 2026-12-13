import numpy as np

from benchmark_utils import real


def test_download_file_url(tmp_path, monkeypatch):
    src = tmp_path / "src.bin"
    src.write_bytes(b"data")
    monkeypatch.setattr(real, "CACHE_DIR", tmp_path / "cache")
    path = real.download(src.as_uri(), "copy.bin")
    assert path.read_bytes() == b"data"
    assert not list(path.parent.glob("*.part"))
    src.unlink()  # present: not downloaded again
    assert real.download(src.as_uri(), "copy.bin") == path


def test_parse_ts():
    text = (
        "#comment\n@problemName toy\n@dimensions 2\n@data\n"
        "1,2,3:4,5,6:a\n7,8,9:10,11,12:b\n"
    )
    X = real.parse_ts(text)
    assert X.shape == (2, 2, 3)
    np.testing.assert_array_equal(X[1, 1], [10, 11, 12])


def test_window_covariances():
    cube = np.random.default_rng(0).standard_normal((18, 18, 10))
    C = real.window_covariances(cube.astype(np.float32), 3, window=9)
    assert C.shape == (4, 3, 3)
    assert C.dtype == np.float64
    assert (np.linalg.eigvalsh(C)[:, 0] > 0).all()


def test_random_subset():
    C = np.arange(10.0)[:, None, None] * np.ones((10, 2, 2))
    S = real.random_subset(C, 4, seed=0)
    assert S.shape == (4, 2, 2)
    assert len(np.unique(S[:, 0, 0])) == 4
    assert real.random_subset(C, 20, seed=0).shape == (10, 2, 2)
