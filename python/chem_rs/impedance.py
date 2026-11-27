"""Fast equivalent-circuit evaluation for ``impedance.py`` (tested with 1.7).

impedance.py evaluates a circuit by writing every parameter *and every
frequency* into a Python source string and ``eval``-ing it, on every call of
the fit's objective function. Here the circuit is parsed once (with
impedance.py's own ``buildCircuit``, fed sentinel values) into a tree, and
each evaluation calls the same element functions with the same values, so
results are bit-identical and fits follow exactly the same path, just
without the string round trip.

* ``wrapCircuit``, ``circuit_fit``, ``predict`` — exact drop-ins (``install()``
  routes impedance.py's ``circuit_fit`` and ``BaseCircuit.predict`` here).
* ``simulate(circuit, parameter_sets, frequencies, constants={})`` (new) —
  evaluate many parameter sets at once in Rust (multi-core), for sweeps,
  Monte-Carlo error propagation or lookup tables. Agrees with impedance.py
  to ~1e-13 relative (complex ``pow``/``tanh`` round differently from NumPy).
"""
import ast
import re
import types

import numpy as np
from impedance.models.circuits import circuits as _circ
from impedance.models.circuits import fitting as _fit
from impedance.models.circuits.elements import circuit_elements

from ._core import impedance as _rs

__all__ = ["compile_circuit", "wrapCircuit", "circuit_fit", "predict", "simulate", "install", "uninstall"]

_up = {"wrapCircuit": _fit.wrapCircuit, "predict": _circ.BaseCircuit.predict}

_SENT = 9.876543210123e299
_FSENT = 7.7e307


class _Unsupported(Exception):
    pass


def _sentinels(n):
    return [_SENT * (1 + 1e-12 * i) for i in range(n)]


_ident = re.compile(r"[A-Za-z_]\w*")


def _parse(src, sent):
    """Parse buildCircuit's eval string into a tree."""
    pos = 0

    def expect(tok):
        nonlocal pos
        if not src.startswith(tok, pos):
            raise _Unsupported(src[pos:pos + 20])
        pos += len(tok)

    def bracket():
        nonlocal pos
        expect("[")
        end = src.index("]", pos)
        body = src[pos - 1:end + 1]
        pos = end + 1
        try:
            vals = ast.literal_eval(body)
        except (ValueError, SyntaxError):
            raise _Unsupported(body)
        if not all(type(v) in (int, float) for v in vals):
            raise _Unsupported(body)
        return vals

    def expr():
        nonlocal pos
        m = _ident.match(src, pos)
        if not m:
            raise _Unsupported(src[pos:pos + 20])
        name = m.group(0)
        pos = m.end()
        expect("(")
        if name in ("s", "p"):
            expect("[")
            kids = [expr()]
            while src.startswith(",", pos):
                pos += 1
                kids.append(expr())
            expect("])")
            return (name, kids)
        params = bracket()
        expect(",")
        f = bracket()
        expect(")")
        if f != [_FSENT]:
            raise _Unsupported("frequencies")
        slots = []
        for v in params:
            if type(v) is float and v in sent:
                slots.append(("p", sent[v]))
            else:
                if type(v) is float and not np.isfinite(v):
                    raise _Unsupported("non-finite constant")
                slots.append(("c", v))
        return ("e", name, slots)

    tree = expr()
    if pos != len(src):
        raise _Unsupported(src[pos:])
    return tree


_cache = {}


def compile_circuit(circuit, constants, n_params):
    """Parse once; returns the tree or raises _Unsupported."""
    try:
        key = (circuit, tuple(sorted(constants.items())), n_params)
        hit = _cache.get(key)
    except TypeError:
        key, hit = None, None
    if hit is not None:
        if isinstance(hit, _Unsupported):
            raise hit
        return hit
    s = _sentinels(n_params)
    try:
        src, used = _fit.buildCircuit(circuit, [_FSENT], *s, constants=constants, eval_string='', index=0)
        tree = _parse(src, {v: i for i, v in enumerate(s)})
    except _Unsupported as e:
        tree = e
    except Exception as e:  # noqa: BLE001 - upstream will raise it again
        tree = _Unsupported(repr(e))
    if key is not None:
        if len(_cache) > 256:
            _cache.clear()
        _cache[key] = tree
    if isinstance(tree, _Unsupported):
        raise tree
    return tree


def _run(node, vals, f):
    kind = node[0]
    if kind == "e":
        p = [vals[i] if t == "p" else i for t, i in node[2]]
        return circuit_elements[node[1]](p, f)
    return circuit_elements[kind]([_run(k, vals, f) for k in node[1]])


def _finite(xs):
    return all(type(x) in (int, float) and x == x and x not in (float("inf"), float("-inf")) for x in xs)


def _evaluate(circuit, constants, frequencies, parameters):
    """``eval(buildCircuit(...)[0], circuit_elements)`` without the string, or None."""
    vals = np.array(parameters).tolist()
    f = np.array(frequencies).tolist()
    if not (isinstance(vals, list) and isinstance(f, list) and _finite(vals) and _finite(f)):
        return None
    try:
        tree = compile_circuit(circuit, constants, len(vals))
    except _Unsupported:
        return None
    return _run(tree, vals, f)


def wrapCircuit(circuit, constants):
    """Drop-in ``impedance.models.circuits.fitting.wrapCircuit``."""
    slow = _up["wrapCircuit"](circuit, constants)

    def wrappedCircuit(frequencies, *parameters):
        x = _evaluate(circuit, constants, frequencies, parameters)
        if x is None:
            return slow(frequencies, *parameters)
        y_real = np.real(x)
        y_imag = np.imag(x)
        return np.hstack([y_real, y_imag])
    return wrappedCircuit


circuit_fit = types.FunctionType(_fit.circuit_fit.__code__, {**_fit.__dict__, "wrapCircuit": wrapCircuit},
                                 "circuit_fit", _fit.circuit_fit.__defaults__)
circuit_fit.__doc__ = _fit.circuit_fit.__doc__


def predict(self, frequencies, use_initial=False):
    """Drop-in ``BaseCircuit.predict``."""
    frequencies = np.array(frequencies, dtype=float)
    if self._is_fit() and not use_initial:
        params = self.parameters_
    else:
        import warnings
        warnings.warn("Simulating circuit based on initial parameters")
        params = self.initial_guess
    x = _evaluate(self.circuit, self.constants, frequencies, params)
    if x is None:
        return _slow_eval(self.circuit, self.constants, frequencies, params)
    return x


def _slow_eval(circuit, constants, frequencies, params):
    return eval(_fit.buildCircuit(circuit, frequencies, *params, constants=constants, eval_string='', index=0)[0],
                circuit_elements)


# ------------------------------------------------------------------ Rust batch simulation

_CODES = {"R": 0, "C": 1, "L": 2, "W": 3, "Wo": 4, "Ws": 5, "CPE": 6, "La": 7, "G": 8, "Gs": 9, "K": 10,
          "Zarc": 11, "TLMQ": 12}
_builtin = {}


def _flatten(node, out):
    """Postfix program: (op, a, b): op 0 = element code a with slot list b,
    op 1 = series of a children, op 2 = parallel of a children."""
    if node[0] == "e":
        name = node[1]
        if name not in _CODES or circuit_elements.get(name) is not _builtin.get(name):
            raise _Unsupported(name)
        out.append((0, _CODES[name], [(1 if t == "p" else 0, float(i)) for t, i in node[2]]))
    else:
        for k in node[1]:
            _flatten(k, out)
        out.append((1 if node[0] == "s" else 2, len(node[1]), []))
    return out


def simulate(circuit, parameter_sets, frequencies, constants=None):
    """Impedance of ``circuit`` for each row of ``parameter_sets``: complex (n_sets, n_freq).

    Equivalent to ``[CustomCircuit(circuit, constants=constants, initial_guess=list(p)).predict(f, use_initial=True)
    for p in parameter_sets]`` (without the warnings)."""
    constants = {} if constants is None else constants
    P = np.atleast_2d(np.asarray(parameter_sets, dtype=float))
    f = np.ascontiguousarray(np.asarray(frequencies, dtype=float).ravel())
    try:
        prog = _flatten(compile_circuit(circuit, constants, P.shape[1]), [])
    except _Unsupported:
        prog = None
    if prog is None:
        out = []
        for p in P:
            x = _evaluate(circuit, constants, f, list(p))
            out.append(_slow_eval(circuit, constants, f, list(p)) if x is None else x)
        return np.array(out, dtype=complex)
    re_, im = _rs.simulate(prog, np.ascontiguousarray(P), f)
    return re_ + 1j * im


def install():
    _fit.wrapCircuit = wrapCircuit
    _circ.BaseCircuit.predict = predict


def uninstall():
    _fit.wrapCircuit = _up["wrapCircuit"]
    _circ.BaseCircuit.predict = _up["predict"]


_builtin.update({k: circuit_elements[k] for k in _CODES})
