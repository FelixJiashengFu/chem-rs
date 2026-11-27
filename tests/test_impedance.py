"""chem_rs.impedance against impedance.py."""
import warnings

import numpy as np
import pytest

pytest.importorskip("impedance")
from impedance.models.circuits import CustomCircuit, Randles  # noqa: E402
from impedance.models.circuits import fitting as fit  # noqa: E402
from impedance.models.circuits.elements import circuit_elements, element  # noqa: E402

from chem_rs import impedance as ri  # noqa: E402

F = np.logspace(5, -2, 60)
CIRCUITS = [
    ("R0", [10.0]),
    ("R0-C0", [10.0, 1e-5]),
    ("R0-p(R1,C1)", [10.0, 100.0, 1e-5]),
    ("R0-p(R1-Wo1,CPE1)-L0", [0.01, 0.02, 0.1, 200.0, 1e-3, 0.9, 1e-7]),
    ("R0-p(R1,C1)-p(R2-W1,C2)", [10.0, 50.0, 1e-6, 80.0, 5.0, 1e-4]),
    ("p(R0,CPE0)-Ws0-G0-Gs0-K0", [10.0, 1e-4, 0.8, 3.0, 0.5, 2.0, 0.1, 4.0, 0.2, 0.7, 5.0, 1e-3]),
    ("R0-Zarc0-TLMQ0-La0", [5.0, 20.0, 1e-3, 0.85, 3.0, 1e-3, 0.9, 1e-6, 0.95]),
    ("p(p(R0,C0),p(R1,C1))-R2", [10.0, 1e-6, 20.0, 1e-5, 3.0]),
    ("R0-CPE1", [1, 2, 1]),  # int parameters
]


def ref_eval(circ, params, f=F, constants=None):
    return eval(fit.buildCircuit(circ, f, *params, constants=constants or {}, eval_string='', index=0)[0],
                circuit_elements)


@pytest.mark.parametrize("circ,p", CIRCUITS)
def test_wrapcircuit_bit_identical(circ, p):
    a = ri.wrapCircuit(circ, {})(F, *p)
    b = fit.wrapCircuit(circ, {})(F, *p)
    assert a.dtype == b.dtype and np.array_equal(a, b, equal_nan=True)


@pytest.mark.parametrize("consts", [{"R0": 3.0}, {"CPE1_1": 0.8}, {"Wo1_1": 200, "L0": 1e-7}])
def test_constants(consts):
    circ = "R0-p(R1-Wo1,CPE1)-L0"
    full = dict(zip(["R0", "R1", "Wo1_0", "Wo1_1", "CPE1_0", "CPE1_1", "L0"],
                    [0.01, 0.02, 0.1, 200.0, 1e-3, 0.9, 1e-7]))
    p = [v for k, v in full.items() if k not in consts]
    assert np.array_equal(ri.wrapCircuit(circ, consts)(F, *p), fit.wrapCircuit(circ, consts)(F, *p))


def test_fit_identical():
    circ = "R0-p(R1-Wo1,CPE1)-L0"
    p = [0.01, 0.02, 0.1, 200.0, 1e-3, 0.9, 1e-7]
    Z = ref_eval(circ, p) * (1 + 0.01 * np.random.default_rng(0).standard_normal(len(F)))
    g = [0.012, 0.025, 0.09, 150, 1.2e-3, 0.85, 1.1e-7]
    a, ea = ri.circuit_fit(F, Z, circ, g)
    b, eb = fit.circuit_fit(F, Z, circ, g)
    assert np.array_equal(a, b) and np.array_equal(ea, eb)
    a, _ = ri.circuit_fit(F, Z, circ, g, weight_by_modulus=True)
    b, _ = fit.circuit_fit(F, Z, circ, g, weight_by_modulus=True)
    assert np.array_equal(a, b)


def test_install_customcircuit_and_randles():
    circ = CustomCircuit("R0-p(R1,C1)-W1", initial_guess=[10, 80, 1e-5, 3])
    Z = ref_eval("R0-p(R1,C1)-W1", [12.0, 100.0, 2e-5, 4.0])
    ref = circ.fit(F, Z).parameters_.copy(), circ.predict(F)
    rnd = Randles(initial_guess=[0.01, 0.005, 0.001, 200, 0.1])
    Zr = ref_eval("R0-p(R1-Wo1,C1)", [0.01, 0.005, 0.1, 200, 1e-3])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref_r = rnd.fit(F, Zr).parameters_.copy()
    ri.install()
    try:
        circ2 = CustomCircuit("R0-p(R1,C1)-W1", initial_guess=[10, 80, 1e-5, 3])
        got = circ2.fit(F, Z).parameters_.copy(), circ2.predict(F)
        rnd2 = Randles(initial_guess=[0.01, 0.005, 0.001, 200, 0.1])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            got_r = rnd2.fit(F, Zr).parameters_.copy()
        assert fit.wrapCircuit is ri.wrapCircuit
    finally:
        ri.uninstall()
    assert np.array_equal(got[0], ref[0]) and np.array_equal(got[1], ref[1]) and np.array_equal(got_r, ref_r)


def test_fallbacks_match():
    # unknown element / bad parameter count / non-finite values go to impedance.py and raise identically
    for circ, p in [("R0-Q0", [1.0, 2.0]), ("R0-C0", [1.0]), ("R0-C0", [1.0, np.inf]), ("R0-C0", [np.nan, 1.0])]:
        def run(f):
            try:
                return ("ok", f(circ, {})(F, *p).tolist())
            except Exception as e:  # noqa: BLE001
                return ("err", type(e).__name__, str(e))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            assert run(ri.wrapCircuit) == run(fit.wrapCircuit)


def test_custom_element():
    if "Xq" not in circuit_elements:
        @element(num_params=1, units=["Ohm"])
        def Xq(p, f):
            return np.array(f) * p[0] + 0j
    assert np.array_equal(ri.wrapCircuit("R0-Xq0", {})(F, 1.0, 2.0), fit.wrapCircuit("R0-Xq0", {})(F, 1.0, 2.0))


@pytest.mark.parametrize("circ,p", CIRCUITS)
def test_simulate_rust(circ, p):
    rng = np.random.default_rng(1)
    P = np.array(p, float) * rng.uniform(0.5, 1.5, (40, len(p)))
    if "CPE" in circ or "Zarc" in circ or "TLMQ" in circ or "La" in circ:
        idx = [i for i, v in enumerate(p) if 0 < v < 1 and isinstance(v, float) and v > 0.5]
        P[:, idx] = np.clip(P[:, idx], 0.3, 1.0)
    got = ri.simulate(circ, P, F)
    want = np.array([ref_eval(circ, list(row)) for row in P], dtype=complex)
    np.testing.assert_allclose(got, want, rtol=1e-12, atol=0)


def test_simulate_integer_powers():
    # CPE / Zarc with integer exponents use NumPy's exact repeated multiplication
    for circ, p in [("R0-CPE0", [1.0, 1e-3, 1.0]), ("R0-CPE0", [1.0, 1e-3, 2.0]), ("Zarc0", [5.0, 1e-3, 3.0])]:
        got = ri.simulate(circ, [p], F)[0]
        np.testing.assert_allclose(got, ref_eval(circ, p), rtol=1e-14)
