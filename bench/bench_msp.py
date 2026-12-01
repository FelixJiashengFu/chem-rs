"""MSP-LLM tooling: the paper's pymatgen + ast scorer vs chem_rs.msp.

Self-contained (synthetic beams shaped like the released ones). With
MSP_LLM_DATA pointing at the MSP-LLM release it also times the real Split 1
evaluation. Run from the repo root: python bench/bench_msp.py
"""
import ast
import os
import random
import time
import warnings

import numpy as np

from chem_rs import msp

warnings.simplefilter("ignore")
from pymatgen.core import Composition  # noqa: E402


def tmin(f, rounds=3):
    best = float("inf")
    for _ in range(rounds):
        t = time.perf_counter()
        f()
        best = min(best, time.perf_counter() - t)
    return best


def fmt(t):
    return f"{t:.2f} s" if t >= 1 else f"{t * 1e3:.3g} ms" if t >= 1e-3 else f"{t * 1e6:.3g} µs"


# --- the scoring rules as the paper's evaluate.py applies them (pymatgen + literal_eval)
def red(f):
    try:
        return Composition(f.strip()).reduced_formula
    except Exception:
        return f


def slot(s):
    try:
        v = ast.literal_eval(s)
        return [str(x) for x in v if x is not None] if isinstance(v, list) else []
    except Exception:
        return []


def ref_eval_pp(gt, preds, ks):
    hits = {k: 0 for k in ks}
    for g, beam in zip(gt, preds):
        gs = {red(p) for p in g}
        c = [{red(p) for p in slot(it[2] if len(it) >= 3 else it[1]) if p} for it in beam if it and len(it) >= 2]
        for k in ks:
            hits[k] += any(x == gs for x in c[:k])
    return {k: v / len(gt) for k, v in hits.items()}


def ref_eval_sop(gt, preds, ks):
    hits = {k: 0 for k in ks}
    for g, beam in zip(gt, preds):
        c = [[msp.normalize_operation(o) for o in slot(it[1] if len(it) == 2 else it[2] if len(it) == 3 else it[3]) if o]
             for it in beam if it and len(it) >= 2]
        g = [msp.normalize_operation(o) for o in g if o]
        for k in ks:
            hits[k] += any(x == g for x in c[:k])
    return {k: v / len(gt) for k, v in hits.items()}


def ref_audit(train, test):
    els = sorted({e.symbol for f in train + test for e in Composition(f).elements})
    idx = {e: i for i, e in enumerate(els)}

    def frac(fs):
        m = np.zeros((len(fs), len(els)))
        for i, f in enumerate(fs):
            c = Composition(f).fractional_composition
            for e, a in c.items():
                m[i, idx[e.symbol]] = a
        return m
    a, b = frac(train), frac(test)
    return np.array([np.abs(a - row).sum(axis=1).min() for row in b])


rnd = random.Random(0)
A = ["La", "Pr", "Nd", "Sm", "Gd", "Y", "Bi", "Ca", "Sr", "Ba"]
B = ["Mn", "Co", "Fe", "Ni", "Ti", "Cr", "Cu", "Zn", "Al", "Ga", "Nb", "Zr"]
OX = {"La": "La2O3", "Pr": "Pr6O11", "Nd": "Nd2O3", "Sm": "Sm2O3", "Gd": "Gd2O3", "Y": "Y2O3", "Bi": "Bi2O3",
      "Ca": "CaCO3", "Sr": "SrCO3", "Ba": "BaCO3", "Mn": "MnO2", "Co": "Co3O4", "Fe": "Fe2O3", "Ni": "NiO",
      "Ti": "TiO2", "Cr": "Cr2O3", "Cu": "CuO", "Zn": "ZnO", "Al": "Al2O3", "Ga": "Ga2O3", "Nb": "Nb2O5",
      "Zr": "ZrO2"}
ALT = {"Sr": "Sr(NO3)2", "Ba": "Ba(NO3)2", "La": "La(NO3)3", "Mn": "Mn2O3", "Co": "CoO", "Fe": "Fe3O4"}
OPS = ["mixing", "heating", "sintering", "annealing", "shaping", "drying", "quenching"]


def target():
    a1, a2 = rnd.sample(A, 2)
    b1, b2 = rnd.sample(B, 2)
    x, y = round(rnd.uniform(0.05, 0.5), 2), round(rnd.uniform(0, 0.3), 2)
    f = f"{a1}{1 - x:g}{a2}{x:g}{b1}" + (f"{1 - y:g}{b2}{y:g}" if y else "") + "O3"
    return f, ([a1, a2, b1] + ([b2] if y else []))


N = 2000
tg, gt_prec, gt_ops, pp, sop = [], [], [], [], []
for _ in range(N):
    f, els = target()
    g = sorted(OX[e] for e in els)
    tg.append(f)
    gt_prec.append(g)
    ops = [rnd.choice(OPS[:4]) for _ in range(rnd.randint(2, 6))]
    gt_ops.append(ops)
    beam = []
    for i in range(10):
        c = [ALT[e] if (e in ALT and rnd.random() < 0.25 * (i > 0)) else OX[e] for e in els]
        rnd.shuffle(c)
        beam.append([f"['oxide']", repr(c)])
    pp.append(beam)
    sb = []
    for i in range(10):
        s = list(ops)
        if i:
            s[rnd.randrange(len(s))] = rnd.choice(OPS)
        sb.append(["['oxide']", "['carbonate', 'oxide']", repr(g), repr(s)])
    sop.append(sb)
ks = [1, 3, 5, 10]
assert all(abs(ref_eval_pp(gt_prec, pp, ks)[k] - msp.eval_pp(gt_prec, pp, ks)[f"top{k}"]["exact"]) < 1e-12 for k in ks)
assert all(abs(ref_eval_sop(gt_ops, sop, ks)[k] - msp.eval_sop(gt_ops, sop, ks)[f"top{k}"]["exact"]) < 1e-12
           for k in ks)

rows = []


def case(what, size, up, rs, label="paper's scorer (pymatgen + ast)"):
    tu, tr = tmin(up), tmin(rs)
    rows.append((what, size, label, tu, tr))
    print(rows[-1], flush=True)


allf = [p for b in pp for it in b for p in ast.literal_eval(it[1])] + tg
case("reduced formula of every name", f"{len(allf):,} formulas", lambda: [red(f) for f in allf],
     lambda: msp.reduced_keys(allf), "pymatgen reduced_formula")
texts = [str([ast.literal_eval(it[0]), ast.literal_eval(it[1])]) for b in pp for it in b]
case("parse beam outputs", f"{len(texts):,} answers", lambda: [ast.literal_eval(t) for t in texts],
     lambda: msp.parse_outputs(texts, False), "ast.literal_eval (no checks)")
case("PP top-K exact match", f"{N:,} targets × 10 beams", lambda: ref_eval_pp(gt_prec, pp, ks),
     lambda: msp.eval_pp(gt_prec, pp, ks))
case("SOP top-K exact match", f"{N:,} targets × 10 beams", lambda: ref_eval_sop(gt_ops, sop, ks),
     lambda: msp.eval_sop(gt_ops, sop, ks))
sets = [ast.literal_eval(it[1]) for b in pp for it in b]
tgt10 = [t for t in tg for _ in range(10)]
case("coverage + mass balance of every candidate", f"{N * 10:,} sets", lambda: None,
     lambda: msp.check_precursor_sets(tgt10, sets), "–")
tr_f, te_f = tg[: int(0.8 * N)], tg[int(0.8 * N):]
case("split audit (nearest L1 neighbour)", f"{len(te_f)} test × {len(tr_f):,} train",
     lambda: ref_audit(tr_f, te_f), lambda: msp.audit_split(tr_f, te_f), "NumPy + pymatgen")

D = os.environ.get("MSP_LLM_DATA")
if D:
    te = msp.load_records(f"{D}/data/test_dataset_ver1.json")
    P = msp.load_predictions(f"{D}/preds/pp_llama_ver1.jsonl")
    S = msp.load_predictions(f"{D}/preds/sop_llama_ver1.jsonl")
    M = msp.load_predictions(f"{D}/preds/msp_llama_ver1.jsonl")
    gp, go = [r["precursors"] for r in te], [r["synthesis_operation"] for r in te]
    t1 = msp.top1_precursors(P)

    def ref_all():
        ref_eval_pp(gp, P, ks)
        ref_eval_sop(go, S, ks)
        [red(p) for t in t1 for p in t]  # the MSP stage re-reduces the PP top-1 sets
    case("paper Split 1, PP + SOP + MSP", f"{len(te):,} targets", ref_all,
         lambda: msp.evaluate(te, pp=P, sop=S, msp=M, pp_top1=t1))

print()
print("| Case | Size | Reference | Reference time | chem_rs.msp | Speed-up |")
print("|---|---|---|---:|---:|---:|")
for what, size, label, tu, tr in rows:
    up = fmt(tu) if label != "–" else "–"
    sp = f"{tu / tr:,.0f}×" if label != "–" else "–"
    print(f"| {what} | {size} | {label} | {up} | {fmt(tr)} | {sp} |")
