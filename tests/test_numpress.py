"""chem_rs.numpress (MS-Numpress codec) and the pymzML integration."""
import base64
import zlib

import numpy as np
import pytest

from chem_rs import numpress as nm

RNG = np.random.default_rng(0)


def mz(n=3000):
    return np.cumsum(RNG.uniform(1e-4, 0.8, n)) + 50.0


@pytest.mark.parametrize("n", [0, 1, 2, 3, 10, 3000])
def test_linear_roundtrip(n):
    v = mz(n)
    fp = nm.optimal_linear_fixed_point(v)
    d = nm.decode_linear(nm.encode_linear(v, fp))
    assert d.shape == v.shape
    if n:
        assert np.abs(d - v).max() <= 0.5 / fp + 1e-12 * v.max()


def test_pic_roundtrip_and_zero_runs():
    c = RNG.integers(0, 2 ** 20, 2000).astype(float)
    c[::5] = 0
    c[100:120] = 0  # runs of zeros (pymzML's pure-Python decode_pic loses them)
    assert np.array_equal(nm.decode_pic(nm.encode_pic(c)), c)


def test_slof_roundtrip():
    s = RNG.uniform(0, 1e7, 2000)
    d = nm.decode_slof(nm.encode_slof(s))
    assert np.all(np.abs(d - s) <= 2e-4 * (s + 1))


def test_matches_pymzml_python_reference():
    ms = pytest.importorskip("pymzml.ms_numpress")
    m = ms.MSNumpress()
    for v in [mz(1000), mz(3), np.array([100.0, 100.0, 100.0, 99.0, 1e3])]:
        e = nm.encode_linear(v)
        m.encoded_data = bytearray(e.tobytes())
        assert np.array_equal(np.array(m.decode_linear()), nm.decode_linear(e))
    s = RNG.uniform(0, 1e6, 500)
    e = nm.encode_slof(s)
    m.encoded_data = bytearray(e.tobytes())
    assert np.array_equal(np.array(m.decode_slof()), nm.decode_slof(e))


def test_corrupt_and_overflow():
    with pytest.raises(ValueError):
        nm.decode_linear(b"\x00" * 5)
    with pytest.raises(ValueError):
        nm.decode_linear(nm.encode_linear(mz(2)).tobytes() + b"\x01")  # half-byte header asks for 8 more nibbles
    with pytest.raises(OverflowError):
        nm.encode_pic(np.array([3e9]))


def _mzml(path, spectra, mz_codec, int_codec, combined_cv=False):
    acc = {"linear": ("MS:1002312", "MS-Numpress linear prediction compression"),
           "slof": ("MS:1002314", "MS-Numpress short logged float compression"),
           "pic": ("MS:1002313", "MS-Numpress positive integer compression")}

    def arr(values, codec, kind):
        raw = {"linear": nm.encode_linear, "slof": nm.encode_slof, "pic": nm.encode_pic}[codec](values).tobytes()
        b64 = base64.b64encode(zlib.compress(raw)).decode()
        a, name = acc[codec]
        if combined_cv:
            a = {"linear": "MS:1002746", "pic": "MS:1002747", "slof": "MS:1002748"}[codec]
            name += " followed by zlib compression"
        zlib_cv = "" if combined_cv else '<cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>'
        kind_cv = ('<cvParam cvRef="MS" accession="MS:1000514" name="m/z array" unitCvRef="MS" '
                   'unitAccession="MS:1000040" unitName="m/z"/>' if kind == "mz" else
                   '<cvParam cvRef="MS" accession="MS:1000515" name="intensity array" unitCvRef="MS" '
                   'unitAccession="MS:1000131" unitName="number of detector counts"/>')
        return (f'<binaryDataArray encodedLength="{len(b64)}">'
                f'<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>'
                f'<cvParam cvRef="MS" accession="{a}" name="{name}"/>'
                f'{zlib_cv}'
                f'{kind_cv}<binary>{b64}</binary></binaryDataArray>')

    specs = []
    for k, (m, i) in enumerate(spectra):
        specs.append(
            f'<spectrum index="{k}" id="scan={k + 1}" defaultArrayLength="{len(m)}">'
            '<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>'
            f'<binaryDataArrayList count="2">{arr(m, mz_codec, "mz")}{arr(i, int_codec, "i")}</binaryDataArrayList>'
            '</spectrum>')
    xml = ('<?xml version="1.0" encoding="utf-8"?>'
           '<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">'
           '<cvList count="1"><cv id="MS" fullName="PSI-MS" version="4.1.0" URI="x"/></cvList>'
           '<run id="r"><spectrumList count="%d">%s</spectrumList></run></mzML>' % (len(specs), "".join(specs)))
    path.write_text(xml)
    return path


@pytest.mark.parametrize("int_codec", ["slof", "pic"])
@pytest.mark.parametrize("combined_cv", [False, True])
def test_pymzml_reads_numpress_after_install(tmp_path, int_codec, combined_cv):
    pymzml = pytest.importorskip("pymzml")
    from chem_rs import pymzml as rpm
    spectra = [(mz(400), np.round(RNG.uniform(0, 1e5, 400))) for _ in range(3)]
    f = _mzml(tmp_path / "np.mzML", spectra, "linear", int_codec, combined_cv)
    original = pymzml.msdata.MsData._decode_to_numpy
    rpm.install()
    try:
        got = [(s.mz.copy(), s.i.copy()) for s in pymzml.run.Reader(str(f))]
    finally:
        rpm.uninstall()
    assert pymzml.msdata.MsData._decode_to_numpy is original
    assert len(got) == 3
    for (m, i), (gm, gi) in zip(spectra, got):
        fp = nm.optimal_linear_fixed_point(m)
        assert np.abs(gm - m).max() <= 0.5 / fp + 1e-9
        if int_codec == "pic":
            assert np.array_equal(gi, i)
        else:
            assert np.all(np.abs(gi - i) <= 2e-4 * (i + 1))
