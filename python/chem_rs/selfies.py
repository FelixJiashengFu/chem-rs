"""Drop-in, Rust-backed replacement for the ``selfies`` package (2.2.0 API).

``encoder`` and ``decoder`` give byte-identical output to upstream. Calls
with ``attribute=True`` or ``compatible=True``, non-ASCII input, and the
rare error paths whose exact message upstream builds itself are handed to
the installed ``selfies`` package, so behaviour (including exception type
and text) is the same as upstream's.

Enhancements: ``encoder_batch``/``decoder_batch`` (multi-core, GIL
released) and ``batch_selfies_to_labels`` returning a NumPy array.
"""
from typing import Dict, Iterable, List, Optional

import numpy as np

from ._core import selfies as _rs

try:  # reuse upstream exception classes when selfies is installed
    import selfies as _up
    from selfies.exceptions import DecoderError, EncoderError
except ImportError:  # pragma: no cover - exercised only without selfies
    _up = None

    class EncoderError(Exception):
        """Exception raised by :func:`encoder`."""

    class DecoderError(Exception):
        """Exception raised by :func:`decoder`."""


def _upstream():
    if _up is None:
        raise RuntimeError("this call needs the reference 'selfies' package: pip install selfies")
    _up.set_semantic_constraints(_rs.get_constraints())
    return _up


def encoder(smiles: str, strict: bool = True, attribute: bool = False):
    """Translate SMILES into SELFIES (see ``selfies.encoder``)."""
    if attribute:
        return _upstream().encoder(smiles, strict=strict, attribute=True)
    status, out = _rs.encoder(smiles, strict)
    if status == 0:
        return out
    if status == 1:
        raise EncoderError(out)
    return _upstream().encoder(smiles, strict=strict)


def decoder(selfies: str, compatible: bool = False, attribute: bool = False):
    """Translate SELFIES into SMILES (see ``selfies.decoder``)."""
    if attribute or compatible:
        return _upstream().decoder(selfies, compatible=compatible, attribute=attribute)
    status, out = _rs.decoder(selfies)
    if status == 0:
        return out
    if status == 1:
        raise DecoderError(out)
    return _upstream().decoder(selfies)


def _batch(results, items, single, errors):
    out: List[Optional[str]] = []
    for (status, text), item in zip(results, items):
        if status == 0:
            out.append(text)
            continue
        try:
            out.append(single(item))
        except (EncoderError, DecoderError):
            if errors == "raise":
                raise
            out.append(None)
    return out


def encoder_batch(smiles: Iterable[str], strict: bool = True, errors: str = "raise") -> List[Optional[str]]:
    """Encode many SMILES in parallel. ``errors="none"`` puts None for failures."""
    if errors not in ("raise", "none"):
        raise ValueError("errors must be 'raise' or 'none'")
    items = list(smiles)
    return _batch(_rs.encoder_batch(items, strict), items, lambda s: encoder(s, strict), errors)


def decoder_batch(selfies: Iterable[str], errors: str = "raise") -> List[Optional[str]]:
    """Decode many SELFIES in parallel. ``errors="none"`` puts None for failures."""
    if errors not in ("raise", "none"):
        raise ValueError("errors must be 'raise' or 'none'")
    items = list(selfies)
    return _batch(_rs.decoder_batch(items), items, decoder, errors)


# --- semantic constraints -------------------------------------------------

def get_preset_constraints(name: str) -> Dict[str, int]:
    return _rs.preset_constraints(name)


def get_semantic_constraints() -> Dict[str, int]:
    return _rs.get_constraints()


def set_semantic_constraints(bond_constraints="default") -> None:
    if isinstance(bond_constraints, str):
        _rs.set_constraints(_rs.preset_constraints(bond_constraints))
    elif isinstance(bond_constraints, dict):
        for k, v in bond_constraints.items():
            if not (isinstance(v, int) and not isinstance(v, bool) and v >= 0):
                raise ValueError("invalid value at bond_constraints['{}'] = {}".format(k, v))
        _rs.set_constraints(dict(bond_constraints))
    else:
        raise ValueError("bond_constraints must be a str or dict")


def get_semantic_robust_alphabet():
    c = _rs.get_constraints()
    out = set()
    for a, cap in c.items():
        if a == "?":
            continue
        for b, m in (("", 1), ("=", 2), ("#", 3)):
            if m <= cap:
                out.add("[{}{}]".format(b, a))
    for i in range(1, 4):
        out.update({"[Ring{}]".format(i), "[=Ring{}]".format(i), "[Branch{}]".format(i),
                    "[=Branch{}]".format(i), "[#Branch{}]".format(i)})
    out.update(["[C]", "[Ring1]", "[Ring2]", "[Branch1]", "[=Branch1]", "[#Branch1]", "[Branch2]",
                "[=Branch2]", "[#Branch2]", "[O]", "[N]", "[=N]", "[=C]", "[#C]", "[S]", "[P]"])
    return out


# --- string utilities -----------------------------------------------------

len_selfies = _rs.len_selfies


def split_selfies(selfies: str):
    yield from _rs.split_selfies(selfies)


def get_alphabet_from_selfies(selfies_iter: Iterable[str]):
    alphabet = set()
    for s in selfies_iter:
        alphabet.update(_rs.split_selfies(s))
    alphabet.discard(".")
    return alphabet


def selfies_to_encoding(selfies, vocab_stoi, pad_to_len=-1, enc_type="both"):
    if enc_type not in ("label", "one_hot", "both"):
        raise ValueError("enc_type must be in ('label', 'one_hot', 'both')")
    n = _rs.len_selfies(selfies)
    if pad_to_len > n:
        selfies += "[nop]" * (pad_to_len - n)
    labels = []
    for ch in _rs.split_selfies(selfies):
        if ch == "." and "." not in vocab_stoi:
            raise KeyError(
                "The SELFIES string contains two unconnected molecules "
                "(given by the '.' character), but vocab_stoi does not "
                "contain the '.' key. Please add it to the vocabulary "
                "or separate the molecules.")
        labels.append(vocab_stoi[ch])
    if enc_type == "label":
        return labels
    width = len(vocab_stoi)
    one_hot = []
    for i in labels:
        row = [0] * width
        row[i] = 1
        one_hot.append(row)
    return one_hot if enc_type == "one_hot" else (labels, one_hot)


def encoding_to_selfies(encoding, vocab_itos, enc_type):
    if enc_type not in ("label", "one_hot"):
        raise ValueError("enc_type must be in ('label', 'one_hot')")
    labels = [row.index(1) for row in encoding] if enc_type == "one_hot" else encoding
    return "".join(vocab_itos[i] for i in labels)


def batch_selfies_to_flat_hot(selfies_batch, vocab_stoi, pad_to_len=-1):
    return [[e for v in selfies_to_encoding(s, vocab_stoi, pad_to_len, "one_hot") for e in v] for s in selfies_batch]


def batch_flat_hot_to_selfies(one_hot_batch, vocab_itos):
    M = len(vocab_itos)
    out = []
    for flat in one_hot_batch:
        if len(flat) % M != 0:
            raise ValueError("size of vector in one_hot_batch not divisible by the length of the vocabulary.")
        rows = [flat[i:i + M] for i in range(0, len(flat), M)]
        out.append(encoding_to_selfies(rows, vocab_itos, "one_hot"))
    return out


def batch_selfies_to_labels(selfies_batch, vocab_stoi, pad_to_len=-1) -> np.ndarray:
    """Label-encode a batch into an ``(n, L)`` int64 array, padded with ``[nop]``.

    Enhancement over upstream (which returns nested lists one string at a time).
    ``L = max(pad_to_len, longest string)``. Raises KeyError for unknown symbols.
    """
    if "[nop]" not in vocab_stoi:
        raise KeyError("'[nop]' must be in vocab_stoi for padding")
    items = list(selfies_batch)
    arr, bad = _rs.batch_labels(items, dict(vocab_stoi), int(pad_to_len), int(vocab_stoi["[nop]"]))
    if bad:
        raise ValueError("malformed SELFIES string, hanging '[' bracket: {!r}".format(items[bad[0]]))
    if (arr < 0).any():
        i, j = np.argwhere(arr < 0)[0]
        raise KeyError(list(_rs.split_selfies(items[i]))[j])
    return arr
