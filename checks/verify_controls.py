"""Verify a regenerated control archive. Optionally compare with the 28 December run."""
from pathlib import Path
import argparse
import csv
import numpy as np
from law_scores import load, T, F, TRAIN, POST

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def rows(name):
    with (OUT / name).open() as stream:
        return list(csv.DictReader(stream))


def verify(previous=None):
    if not __debug__:
        raise SystemExit("Leave assertions enabled.")
    datasets = []
    for sample, count, expected in [
        ("grid9000", 94, [903, 902, 920]),
        ("new9000", 32, [301, 312, 317]),
    ]:
        a = np.load(OUT / (sample + ".npy"), allow_pickle=False)
        assert a.shape == (count, 4, 3, 14) and np.isfinite(a).all()
        costs, degree = load(sample)
        np.testing.assert_allclose(a[:, 0, :, 1:], costs[:, :, :13], rtol=0, atol=1e-10)
        np.testing.assert_allclose(a[:, 0, :, 0], degree, rtol=0, atol=1e-12)
        np.testing.assert_array_equal(a[:, 0, :, 0], a[:, 2, :, 0])
        assert np.all(a[:, 1:, :, 1:] >= T - 1e-10)
        assert np.all(np.diff(a[..., 1:], axis=2) <= 1e-10)
        assert np.all(np.diff(a[..., 0], axis=2) >= 0)
        if previous is not None:
            old = np.load(previous / "results" / (sample + ".npy"), allow_pickle=False)
            np.testing.assert_allclose(old[:, :3], a[:, :3], rtol=0, atol=1e-11)
            np.testing.assert_allclose(old[..., 0], a[..., 0], rtol=0, atol=1e-11)
            change = a[:, 3, :, 1:] - old[:, 3, :, 1:]
            assert (change >= -1e-11).all()
            changed = (change > 1e-11).sum(axis=(0, 2))
            np.testing.assert_array_equal(changed, expected)
            print(sample, "changed costs by degree", changed)
        datasets.append(a[..., 1:])

    train, test = datasets
    x = train[..., TRAIN]
    k = (x * T[TRAIN]).sum(axis=(0, 3)) / (x * x).sum(axis=(0, 3))
    mean = test.mean(axis=0)
    b = (mean / T) / (mean[..., T == 2] / 2)
    expected = [[.8288, .8122, .8040], [1.0172, 1.0114, 1.0094],
                [.9998, 1.0025, 1.0031], [1.0178, 1.0100, 1.0083]]
    np.testing.assert_allclose(b[..., -1], expected, atol=.00005, rtol=0)
    def score(law):
        z = k[..., None] * mean[..., POST]
        return 100 * (np.abs(z - law[POST]) / law[POST]).mean(axis=-1)
    mf, mt = score(F), score(T)
    assert (mf[0] < mt[0]).all() and (mf[1:] > mt[1:]).all()
    for filename, fields in [
        ("scores.csv", {"B5": b[..., -1], "k": k, "Mf": mf, "MT": mt, "gap": mt-mf}),
        ("profiles.csv", {"T": np.broadcast_to(T, mean.shape), "W": mean, "B": b}),
        ("paired_difference.csv", {"B5_same_edges_minus_fiber": b[2, :, -1]-b[0, :, -1]}),
    ]:
        data = rows(filename)
        for name, reference in fields.items():
            actual = [float(row[name]) for row in data]
            np.testing.assert_allclose(actual, reference.ravel(), rtol=0, atol=1e-10)
    print("Verified all four designs, all three degrees and all 13 rest times.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", nargs="?", type=Path)
    verify(parser.parse_args().previous)
