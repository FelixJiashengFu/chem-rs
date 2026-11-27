"""chem_rs.matchms against matchms."""
import numpy as np
import pytest

matchms = pytest.importorskip("matchms")
from matchms import Spectrum  # noqa: E402
from matchms.similarity import CosineGreedy, ModifiedCosineGreedy  # noqa: E402

from chem_rs import matchms as rm  # noqa: E402


def spectra(seed, n=40, grid=False):
    rng = np.random.default_rng(seed)
    out = []
    base = np.sort(rng.uniform(50, 900, 60))
    for _ in range(n):
        k = int(rng.integers(0, 80))
        if grid:  # shared m/z values -> many ties and near-tolerance matches
            mz = np.sort(rng.choice(np.round(base, 2), size=min(k, 60), replace=False)
                         + rng.choice([0, 0.005, -0.0099, 0.0101], size=min(k, 60)))
            mz = np.unique(mz)
            inten = rng.choice([1.0, 0.5, 0.25], size=mz.size)
        else:
            mz = np.sort(rng.uniform(50, 1000, k))
            inten = rng.uniform(0, 1, k) ** 3
        out.append(Spectrum(mz=mz.astype(float), intensities=inten.astype(float),
                            metadata={"precursor_mz": float(rng.uniform(300, 950))}))
    return out


KW = [dict(), dict(tolerance=0.1), dict(mz_power=1.0, intensity_power=0.5), dict(noise_cutoff=0.0, remove_precursor=False),
      dict(tolerance=0.02, mz_power=0.5, intensity_power=2.0)]


def close(a, b):
    assert a["matches"] == b["matches"]
    assert abs(float(a["score"]) - float(b["score"])) <= 1e-12 * max(1.0, abs(float(b["score"])))


@pytest.mark.parametrize("kw", KW)
@pytest.mark.parametrize("grid", [False, True])
@pytest.mark.parametrize("cls", ["CosineGreedy", "ModifiedCosineGreedy"])
def test_pair(kw, grid, cls):
    up, rs = getattr(matchms.similarity, cls)(**kw), getattr(rm, cls)(**kw)
    S = spectra(len(kw) + grid, 30, grid)
    for i in range(len(S)):
        for j in range(len(S)):
            close(rs.pair(S[i], S[j]), up.pair(S[i], S[j]))


@pytest.mark.parametrize("cls", ["CosineGreedy", "ModifiedCosineGreedy"])
def test_matrix(cls):
    S, T = spectra(1, 25), spectra(2, 17, True)
    up, rs = getattr(matchms.similarity, cls)(), getattr(rm, cls)()
    for a, b in [(S, None), (S, T)]:
        x = rs.matrix(a, b, progress_bar=False)
        y = up.matrix(a, b, progress_bar=False)
        np.testing.assert_array_equal(x.to_array("matches"), y.to_array("matches"))
        np.testing.assert_allclose(x.to_array("score"), y.to_array("score"), rtol=1e-12, atol=1e-15)
