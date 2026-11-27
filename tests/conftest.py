import numpy as np
import pytest


def assert_close(rust, ref, rtol=1e-12, atol=0.0, label="", min_frac=0.5):
    rust = np.asarray(rust, dtype=float)
    ref = np.asarray(ref, dtype=float)
    assert rust.shape == ref.shape, (label, rust.shape, ref.shape)
    # NaN in the reference marks inputs the original library rejects (raises on);
    # those points are outside the shared domain and are not compared.
    both_nan = np.isnan(ref)
    assert (~both_nan).sum() >= max(1, int(min_frac * ref.size)), f"{label}: too few comparable points"
    ok = both_nan | np.isclose(rust, ref, rtol=rtol, atol=atol)
    if not ok.all():
        i = np.flatnonzero(~ok.ravel())[0]
        raise AssertionError(f"{label}: {(~ok).sum()} mismatches; first at {i}: rust={rust.ravel()[i]!r} ref={ref.ravel()[i]!r}")


@pytest.fixture(scope="session")
def rng():
    return np.random.default_rng(20261127)


def rdkit_corpus(n_random=3, seed=7):
    """Real molecules from the .smi files shipped inside the rdkit wheel, each
    written canonical-aromatic, kekulized and in `n_random` random atom orders."""
    import glob
    import os
    import random
    rdkit = pytest.importorskip("rdkit")
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    base = os.path.dirname(rdkit.__file__)
    files = sorted(glob.glob(os.path.join(base, "Contrib", "**", "*.smi"), recursive=True))
    rnd = random.Random(seed)
    seen, out = set(), []
    for f in files:
        with open(f, errors="ignore") as fh:
            for line in fh:
                tok = line.split()
                if not tok:
                    continue
                m = Chem.MolFromSmiles(tok[0])
                if m is None:
                    continue
                can = Chem.MolToSmiles(m)
                if can in seen:
                    continue
                seen.add(can)
                out.append(can)
                try:
                    k = Chem.Mol(m)
                    Chem.Kekulize(k, clearAromaticFlags=True)
                    out.append(Chem.MolToSmiles(k, kekuleSmiles=True))
                except Exception:
                    pass
                for _ in range(n_random):
                    out.append(Chem.MolToSmiles(m, doRandom=True, canonical=False))
    rnd.shuffle(out)
    return out
