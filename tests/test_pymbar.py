"""chem_rs.pymbar against pymbar.timeseries."""
import numpy as np
import pytest

pytest.importorskip("pymbar")
from pymbar import timeseries as ts  # noqa: E402
from pymbar.utils import ParameterError  # noqa: E402

from chem_rs import pymbar as rp  # noqa: E402

UP = rp._up


def series():
    rng = np.random.default_rng(0)
    out = {}
    for tau in (0.5, 3.0, 20.0):
        x = np.empty(3000)
        x[0] = 0
        a = np.exp(-1 / tau)
        e = rng.standard_normal(3000)
        for i in range(1, 3000):
            x[i] = a * x[i - 1] + np.sqrt(1 - a * a) * e[i]
        out[f"ar1-{tau}"] = x
    out["walk"] = np.cumsum(rng.standard_normal(1500))
    out["drift"] = np.concatenate([np.linspace(5, 0, 300), rng.standard_normal(1200)])
    out["noise"] = rng.standard_normal(257)
    out["ints-as-float"] = rng.integers(-3, 4, 400).astype(float)
    out["short"] = np.array([1.0, 2.0, 0.5])
    out["two"] = np.array([1.0, 2.0])
    out["tail-constant"] = np.concatenate([rng.standard_normal(200), np.full(50, 2.0)])
    out["big-offset"] = 1e8 + rng.standard_normal(1000)
    return out


S = series()


def call(f, *a, **k):
    try:
        return ("ok", f(*a, **k))
    except Exception as e:  # noqa: BLE001
        return ("err", type(e), str(e))


def same(x, y):
    assert x[0] == y[0], (x, y)
    if x[0] == "err":
        assert x[1:] == y[1:]
        return
    a, b = x[1], y[1]
    if isinstance(a, tuple):
        assert len(a) == len(b)
        for u, v in zip(a, b):
            assert type(u) is type(v) and (u == v or (u != u and v != v)), (a, b)
    elif isinstance(a, list):
        assert a == b
    else:
        assert type(a) is type(b) and (a == b or (a != a and b != b)), (a, b)


@pytest.mark.parametrize("name", list(S))
@pytest.mark.parametrize("kw", [dict(), dict(fast=True), dict(mintime=10), dict(mintime=0, fast=True)])
def test_statistical_inefficiency(name, kw):
    x = S[name]
    same(call(rp.statistical_inefficiency, x, **kw), call(UP["statistical_inefficiency"], x, **kw))
    y = np.roll(x, 3) * 0.5 + x
    same(call(rp.statistical_inefficiency, x, y, **kw), call(UP["statistical_inefficiency"], x, y, **kw))


@pytest.mark.parametrize("name", list(S))
@pytest.mark.parametrize("kw", [dict(), dict(fast=False), dict(nskip=7)])
def test_detect_equilibration(name, kw):
    x = S[name]
    if x.size > 1500 and kw.get("fast") is False:
        x = x[:600]
    same(call(rp.detect_equilibration, x, **kw), call(UP["detect_equilibration"], x, **kw))


@pytest.mark.parametrize("name", list(S))
@pytest.mark.parametrize("kw", [dict(), dict(fast=True), dict(conservative=True), dict(g=2.5)])
def test_subsample(name, kw):
    x = S[name]
    same(call(rp.subsample_correlated_data, x, **kw), call(UP["subsample_correlated_data"], x, **kw))


def test_errors_and_fallbacks():
    with pytest.raises(ParameterError, match="sigma_AB"):
        rp.statistical_inefficiency(np.ones(10))
    with pytest.raises(ParameterError, match="same dimensions"):
        rp.statistical_inefficiency(np.ones(10), np.ones(9))
    lst = [1.0, 3.0, 2.0, 5.0, 4.0]
    assert rp.statistical_inefficiency(lst) == UP["statistical_inefficiency"](lst)
    i = np.arange(50) % 7
    assert rp.statistical_inefficiency(i) == UP["statistical_inefficiency"](i)


def test_install_alchemlyb():
    pytest.importorskip("alchemlyb")
    from alchemlyb.preprocessing import subsampling as sub
    rp.install()
    try:
        assert ts.statistical_inefficiency is rp.statistical_inefficiency
        assert sub._detect_equilibration is rp.detect_equilibration
    finally:
        rp.uninstall()
    assert sub._detect_equilibration is UP["detect_equilibration"]
