"""chem_rs.msp against independent references: pymatgen for formula
equality, a plain-Python port of the paper's scoring rules for the metrics,
and (when MSP_LLM_DATA points at the MSP-LLM release) the paper's numbers."""
import ast
import json
import math
import os
import random
from collections import Counter

import pytest

from chem_rs import msp

# ---------------------------------------------------------------- prompts

PP_SR3SM = (
    "Task:\nGiven the target compound ['Sr3Sm(PO4)3'], first classify its material group and must select the "
    "precursor needed to synthesize the target. Typically, two or more precursors are required.\nThe possible "
    "material groups are: ['oxide', 'alloy', 'phosphate', 'pyrophosphate', 'halide', 'oxyhalide', 'carbide', "
    "'nitride', 'selenide', 'sulfide', 'other'].\nOutput format:\n[['material group'], ['precursor1', "
    "'precursor2', ..., 'precursorN']]\nReturn only the Python list of single-quoted strings with no extra text "
    "or explanation.")


def test_pp_prompt_is_the_training_prompt():
    assert msp.pp_prompt("Sr3Sm(PO4)3") == PP_SR3SM
    m = msp.pp_messages("Sr3Sm(PO4)3")
    assert m[0] == {"role": "system", "content": "You are an expert solid-state chemist planning a material synthesis."}
    assert m[1]["content"] == PP_SR3SM


def test_sop_prompt_formats():
    prec = ["(NH4)2HPO4", "Sm2O3", "SrCO3"]
    ctx = msp.context_text("Sr3Sm(PO4)3", "None", "None", "None", "Valence Changes")
    with_ctx = msp.sop_prompt("Sr3Sm(PO4)3", prec, ctx)
    assert with_ctx.startswith("[PRECURSOR_TYPES]\ntypes_present: carbonate, ammonium, oxide\n[/PRECURSOR_TYPES]\n\n\n")
    assert ("\n\nSynthesis context:Host material: Sr3Sm(PO4)3. Dopant or substitution: None. Material class: None. "
            "Functional property: None. Composition control: Valence Changes.\n\nTypically") in with_ctx
    assert with_ctx.endswith("no extra text or explanation.\n\n")
    plain = msp.sop_prompt("Sr3Sm(PO4)3", prec)
    assert "Synthesis context" not in plain
    assert plain.endswith("no extra text or explanation.\n")
    assert "['heating', 'sintering', 'annealing', 'mixing', 'shaping', 'quenching', 'drying'].\n\n\nTypically" in plain
    # Python repr quoting of awkward names
    assert "[\"Li'X\"]" in msp.pp_prompt("Li'X")


# ---------------------------------------------------------------- formulas

def _random_formulas(n, seed=3):
    from pymatgen.core.periodic_table import Element
    syms = [e.symbol for e in Element if e.Z <= 103]
    rnd = random.Random(seed)
    out = []
    for _ in range(n):
        k = rnd.randint(1, 4)
        els = rnd.sample(syms, k)
        integer = rnd.random() < 0.6
        amts = [rnd.randint(1, 6) if integer else round(rnd.uniform(0.01, 4), rnd.choice([1, 2, 3])) for _ in els]
        f = "".join(e + ("" if a == 1 else f"{a:g}") for e, a in zip(els, amts))
        out.append(f)
        m = rnd.randint(2, 4)  # the same compound written m times over
        out.append("".join(e + f"{a * m:g}" for e, a in zip(els, amts)))
        if k >= 2:  # and with a bracketed group
            out.append(f"{els[0]}{amts[0]:g}(" + "".join(e + f"{a:g}" for e, a in zip(els[1:], amts[1:])) + f"){m}")
    return out


@pytest.mark.filterwarnings("ignore::UserWarning")
def test_reduced_key_partitions_like_pymatgen():
    pytest.importorskip("pymatgen")
    from pymatgen.core import Composition
    fs = _random_formulas(1500) + ["Sr3Sm(PO4)3", "Sr6Sm2P6O24", "LiFePO4", "Li3Fe3(PO4)3", "La0.7Sr0.3MnO3",
                                   "La1.4Sr0.6Mn2O6", "Ca(OH)2", "CaO2H2", "H2O", "D2O"]
    keys = msp.reduced_keys(fs)
    ref = []
    for f in fs:
        try:
            ref.append(Composition(f).reduced_formula)
        except Exception:
            ref.append(None)
    k2r, r2k = {}, {}
    for f, k, r in zip(fs, keys, ref):
        if r is None:
            continue
        assert k2r.setdefault(k, r) == r, (f, k, r, k2r[k])
        assert r2k.setdefault(r, k) == k, (f, k, r, r2k[r])
    assert msp.reduced_key("Sr3Sm(PO4)3") == msp.reduced_key("Sr6Sm2P6O24")
    assert msp.reduced_key("La0.7Sr0.3MnO3") != msp.reduced_key("La0.67Sr0.33MnO3")


def test_formula_errors_and_composition():
    assert dict(msp.composition("Ca(OH)2")) == {"Ca": 1.0, "O": 2.0, "H": 2.0}
    for bad in ["", "Samarium2O3", "123", "CaCl2·2H2O"]:
        assert not msp.is_valid_formula(bad)
    assert msp.chemical_system("SrTiO3") == "O-Sr-Ti"


# ---------------------------------------------------------------- vocabularies

@pytest.mark.parametrize("formula,group", [
    ("SrTiO3", "oxide"), ("Sr3Sm(PO4)3", "phosphate"), ("Ca2P2O7", "pyrophosphate"), ("CsPbBr3", "halide"),
    ("BiOCl", "oxyhalide"), ("WC", "carbide"), ("GaN", "nitride"), ("Bi2Se3", "selenide"), ("CdS", "sulfide"),
    ("Ni3Al", "alloy"), ("LiH", "hydride"),
])
def test_material_group(formula, group):
    assert msp.material_group(formula) == group


def test_precursor_types():
    assert msp.types_present(["(NH4)2HPO4", "Sm2O3", "SrCO3"]) == ["carbonate", "ammonium", "oxide"]
    assert [msp.precursor_type(p) for p in ["Co3O4", "CoCO3", "NH4NO3", "Ni", "LiH2PO4"]] == \
        ["oxide", "carbonate", "nitrate", "other", "phosphate"]


# ---------------------------------------------------------------- parsing

def test_parse_output():
    c = msp.parse_output("[['phosphate'], ['NH4H2PO4', 'Sm2O3', 'SrCO3']]", False)
    assert c["issues"] == [] and not c["repaired"] and c["precursors"] == ["NH4H2PO4", "Sm2O3", "SrCO3"]
    t = msp.parse_output("[['oxide'], ['La2O3', 'Mn", False)
    assert t["repaired"] and t["precursors"] == ["La2O3"]
    s = msp.parse_output("Answer: [['oxide'], ['carbonate', 'oxide'], ['SrCO3', 'TiO2'], ['Mix', 'calcination']]",
                         True)
    assert s["operations"] == ["mixing", "heating"] and s["issues"] == []
    bad = msp.parse_output("[['spinel'], ['Xx2O3']]", False)
    assert any("material group" in i for i in bad["issues"]) and any("Xx2O3" in i for i in bad["issues"])
    assert msp.parse_output("no list here", False) is None
    assert msp.parse_slot("('a', \"b\\'c\")") == []  # slots must be list literals
    assert msp.parse_slot("['a', \"b'c\"]") == ["a", "b'c"]
    assert [x["precursors"] for x in msp.parse_outputs(["[['oxide'], ['MgO']]"] * 3, False)] == [["MgO"]] * 3


# ---------------------------------------------------------------- metrics

def _lev(a, b):
    d = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        prev, d[0] = d[0], i
        for j in range(1, len(b) + 1):
            prev, d[j] = d[j], min(d[j] + 1, d[j - 1] + 1, prev + (a[i - 1] != b[j - 1]))
    return d[-1]


def _ned(p, g):
    return 1.0 if not p and not g else 1.0 - _lev(p, g) / max(len(p), len(g))


def _lcs_f1(p, g):
    if not p or not g:
        return 0.0
    d = [[0] * (len(g) + 1) for _ in range(len(p) + 1)]
    for i in range(len(p)):
        for j in range(len(g)):
            d[i + 1][j + 1] = d[i][j] + 1 if p[i] == g[j] else max(d[i][j + 1], d[i + 1][j])
    lcs = d[-1][-1]
    return 0.0 if not lcs else 2 * (lcs / len(p)) * (lcs / len(g)) / (lcs / len(p) + lcs / len(g))


def _msf1(p, g):
    m = sum((Counter(p) & Counter(g)).values())
    return 0.0 if not m else 2 * (m / len(p)) * (m / len(g)) / (m / len(p) + m / len(g))


def test_sequence_metrics(rng):
    ops = list(msp.OPERATIONS)
    for _ in range(300):
        p = [ops[i] for i in rng.integers(0, 4, rng.integers(0, 8))]
        g = [ops[i] for i in rng.integers(0, 4, rng.integers(1, 8))]
        assert math.isclose(msp.ned_similarity(p, g), _ned(p, g), abs_tol=1e-12)
        assert math.isclose(msp.lcs_f1(p, g), _lcs_f1(p, g), abs_tol=1e-12)
        assert math.isclose(msp.multiset_f1(p, g), _msf1(p, g), abs_tol=1e-12)


def _ref_scores(gt_prec, gt_ops, pp, sop, ks):
    """The paper's scoring, written out in Python with pymatgen."""
    from pymatgen.core import Composition

    def red(f):
        try:
            return Composition(f.strip()).reduced_formula
        except Exception:
            return f.strip()

    def slot(s):
        try:
            v = ast.literal_eval(s)
            return [str(x) for x in v if x is not None] if isinstance(v, list) else []
        except Exception:
            return []

    def ops_of(seq):
        return [msp.normalize_operation(o) for o in seq if o]

    hits = {k: 0 for k in ks}
    for g, beam in zip(gt_prec, pp):
        gs = {red(p) for p in g}
        c = [{red(p) for p in slot(it[1]) if p} for it in beam]
        for k in ks:
            hits[k] += any(x == gs for x in c[:k])
    out_pp = {k: hits[k] / len(gt_prec) for k in ks}
    exact, ned = {k: 0 for k in ks}, {k: 0.0 for k in ks}
    for g, beam in zip(gt_ops, sop):
        go = ops_of(g)
        c = [ops_of(slot(it[3])) for it in beam]
        for k in ks:
            exact[k] += any(x == go for x in c[:k])
            ned[k] += max([_ned(x, go) for x in c[:k]], default=0.0)
    n = len(gt_ops)
    return out_pp, {k: exact[k] / n for k in ks}, {k: ned[k] / n for k in ks}


def test_eval_matches_reference(rng):
    pytest.importorskip("pymatgen")
    pool = ["SrCO3", "TiO2", "Sr2(CO3)2", "La2O3", "MnO2", "Mn2O4", "CaCO3", "Li2CO3", "Fe2O3", "NH4H2PO4"]
    ops = ["mixing", "heating", "Heat", "sintering", "annealing", "drying", ""]
    gt_prec, gt_ops, pp, sop = [], [], [], []
    for _ in range(120):
        g = list(rng.choice(pool, rng.integers(2, 4), replace=False))
        gt_prec.append(g)
        gt_ops.append([o for o in rng.choice(ops[:-1], rng.integers(1, 5))])
        beam = []
        for _ in range(int(rng.integers(0, 6))):
            cand = g if rng.random() < 0.3 else list(rng.choice(pool, rng.integers(2, 4), replace=False))
            beam.append(["['oxide']", repr([str(x) for x in cand])])
        pp.append(beam)
        sb = []
        for _ in range(int(rng.integers(0, 6))):
            seq = gt_ops[-1] if rng.random() < 0.3 else list(rng.choice(ops, rng.integers(1, 5)))
            sb.append(["['oxide']", "['oxide']", "['x']", repr([str(x) for x in seq])])
        sop.append(sb)
    ks = [1, 3, 5]
    ref_pp, ref_exact, ref_ned = _ref_scores(gt_prec, gt_ops, pp, sop, ks)
    a = msp.eval_pp(gt_prec, pp, ks)
    b = msp.eval_sop(gt_ops, sop, ks)
    for k in ks:
        assert math.isclose(a[f"top{k}"]["exact"], ref_pp[k], abs_tol=1e-12)
        assert math.isclose(b[f"top{k}"]["exact"], ref_exact[k], abs_tol=1e-12)
        assert math.isclose(b[f"top{k}"]["ned"], ref_ned[k], abs_tol=1e-12)


@pytest.mark.parametrize("score,args,field", [
    (msp.eval_pp, ([["NaCl"]], []), "pp_beams"),
    (msp.eval_sop, ([["mixing"]], [[], []]), "sop_beams"),
    (msp.eval_msp, ([["NaCl"]], [], [["NaCl"]], [[]]), "gt_operations"),
    (msp.eval_msp, ([["NaCl"]], [["mixing"]], [], [[]]), "pp_top1"),
    (msp.eval_msp, ([["NaCl"]], [["mixing"]], [["NaCl"]], []), "msp_beams"),
    (msp.eval_msp_relaxed, ([], [["NaCl"]], [["mixing"]], [["NaCl"]], [[]]), "targets"),
])
def test_evaluation_rejects_misaligned_rows(score, args, field):
    with pytest.raises(ValueError, match=rf"{field} must contain one entry per reference record"):
        score(*args)


def test_evaluate_reuses_generator_records_and_cutoffs_across_stages():
    records = iter([{"precursors": ["NaCl"], "synthesis_operation": ["mixing"]}])
    scores = msp.evaluate(records, pp=[[]], sop=[[]], ks=iter([1, 3]))
    for stage in ("pp", "sop"):
        assert scores[stage]["n"] == 1
        assert scores[stage]["top1"]["exact"] == scores[stage]["top3"]["exact"] == 0.0


# ---------------------------------------------------------------- chemistry

def test_coverage_and_mass_balance():
    assert msp.coverage("SrTiO3", ["SrCO3"]) == (["Ti"], [])
    assert msp.coverage("SrTiO3", ["SrCO3", "TiO2", "BaCO3"]) == ([], ["Ba"])
    x = msp.mass_balance("La1.2Ca1.8Mn2O7", ["CaCO3", "La2O3", "MnO2"])
    assert x == pytest.approx([1.8, 0.6, 2.0])
    assert msp.mass_balance("SrTiO3", ["SrCO3", "TiO2", "BaCO3"]) is None
    # Si from two precursors: the split is not fixed, but a positive one exists
    x = msp.mass_balance("BaSi2O2N2", ["BaCO3", "Si3N4", "SiO2"])
    assert x is not None and min(x) > 0 and 3 * x[1] + x[2] == pytest.approx(2.0)
    assert msp.mass_balance("SrCo0.85Fe0.1O3", ["Co3O4", "Fe2O3", "SrCoO3"]) is None
    assert msp.check_precursor_sets(["SrTiO3", "SrTiO3", "SrTiO3"], [["SrCO3", "TiO2"], ["SrCO3"], ["Xx"]]) == \
        [(True, True, True), (True, False, False), (False, False, False)]


# ---------------------------------------------------------------- splits

def _toy_records():
    rnd = random.Random(0)
    recs = []
    for a in ["La", "Pr", "Nd", "Sm", "Gd"]:
        for b in ["Mn", "Co", "Fe", "Ni"]:
            for x in [0.1, 0.2, 0.3, 0.33]:
                recs.append({"target": [f"{a}{1 - x:g}Sr{x:g}{b}O3"],
                             "precursors": [f"{a}2O3", "SrCO3", f"{b}O" if b != "Mn" else "MnO2"],
                             "synthesis_operation": rnd.choice([["mixing", "heating"], ["mixing", "heating", "sintering"]])})
    return recs


def test_split_and_audit():
    recs = _toy_records()
    for by in ["formula", "reduced", "chemical_system"]:
        tr, va, te = msp.split_records(recs, by=by, frac_valid=0.2, frac_test=0.2, seed=1)
        assert len(tr) + len(va) + len(te) == len(recs) and te and tr
        k = set(msp.group_keys([r["target"][0] for r in tr], by))
        assert not k & set(msp.group_keys([r["target"][0] for r in te], by))
    tr, _, te = msp.split_records(recs, by="formula", frac_valid=0.2, frac_test=0.2, seed=1)
    a = msp.audit_split(tr, te)
    assert a["same_text"] == 0 and a["same_chemical_system"] > 0.5
    tr, _, te = msp.split_records(recs, by="chemical_system", frac_valid=0.2, frac_test=0.2, seed=1)
    a = msp.audit_split(tr, te)
    assert a["same_chemical_system"] == 0
    assert a["nearest_l1"].shape == (len(te),) and (a["nearest_index"] >= 0).all()


def test_split_records_accepts_a_single_pass_iterator():
    records = _toy_records()
    assert msp.split_records(iter(records)) == msp.split_records(records)


# ---------------------------------------------------------------- baseline and rerank

def test_frequency_baseline():
    recs = _toy_records()
    fb = msp.FrequencyBaseline().fit(recs)
    top = fb.predict_precursors("La0.75Sr0.25CoO3", 3)
    assert top[0] == ["CoO", "La2O3", "SrCO3"]
    assert fb.predict_operations(["La2O3", "SrCO3", "CoO"], 2)[0] in (["mixing", "heating"],
                                                                      ["mixing", "heating", "sintering"])
    r = msp.evaluate(recs, pp=fb.pp_beams([x["target"][0] for x in recs]))
    assert r["pp"]["top1"]["exact"] == 1.0


def test_rerank_beams():
    beams = [[["['oxide']", "['TiO2', 'SrCO3']"], ["['other']", "['SrCO3', 'TiO2']"],
              ["['oxide']", "['BaCO3', 'TiO2']"], ["['oxide']", "['SrO', 'TiO2']"]]]
    d = msp.rerank_beams(["SrTiO3"], beams)
    assert [it[1] for it in d[0]] == ["['TiO2', 'SrCO3']", "['BaCO3', 'TiO2']", "['SrO', 'TiO2']"]
    b = msp.rerank_beams(["SrTiO3"], beams, require_balance=True)
    assert [it[1] for it in b[0]] == ["['TiO2', 'SrCO3']", "['SrO', 'TiO2']", "['BaCO3', 'TiO2']"]


# ---------------------------------------------------------------- planner

def _fake_generator(calls):
    def gen(task, messages, n, max_new_tokens):
        calls.append((task, messages, n, max_new_tokens))
        if task == "pp":
            return [("[['oxide'], ['SrCO3', 'TiO2']]", -0.10), ("[['oxide'], ['BaCO3', 'TiO2']]", -0.15),
                    ("[['oxide'], ['TiO2', 'SrCO3']]", -0.40), ("[['oxide'], ['SrO', 'TiO2']]", -0.90),
                    ("I cannot answer", -2.0)][:n]
        prec = ast.literal_eval(messages[1]["content"].split("selected precursors ")[1].split(",\n")[0])
        p = repr(prec)
        return [(f"[['oxide'], ['oxide'], {p}, ['mixing', 'heating']]", -0.2),
                (f"[['oxide'], ['oxide'], {p}, ['mixing', 'heat']]", -0.3),
                (f"[['oxide'], ['oxide'], ['MgO'], ['mixing', 'heating', 'sintering']]", -0.5)][:n]
    return gen


def test_planner_with_stand_in_generator():
    calls = []
    pl = msp.Planner(_fake_generator(calls), top_m=2)
    pp = pl.precursors("SrTiO3")
    assert pp[0]["precursors"] == ["SrCO3", "TiO2"] and pp[0]["count"] == 2 and pp[0]["balances"]
    assert pp[0]["amounts"] == pytest.approx([1.0, 1.0])
    ba = next(c for c in pp if c["precursors"] == ["BaCO3", "TiO2"])
    assert ba["covers"] is False and ba["balances"] is False
    assert any(c["issues"] for c in pp)  # the unparsable beam is kept, flagged
    routes = pl.plan("SrTiO3")
    # BaCO3 + TiO2 is skipped; SrCO3 + TiO2 and SrO + TiO2 go to SOP
    assert {tuple(r.precursors) for r in routes} == {("SrCO3", "TiO2"), ("SrO", "TiO2")}
    best = routes[0]
    assert best.precursors == ["SrCO3", "TiO2"] and best.operations == ["mixing", "heating"]
    assert best.score == pytest.approx(best.pp_score + best.sop_score)
    assert any("different precursors" in i for r in routes for i in r.issues)
    sop_calls = [c for c in calls if c[0] == "sop"]
    assert len(sop_calls) == 2 and all(c[3] == 256 for c in sop_calls)
    assert "Synthesis context" not in sop_calls[0][1][1]["content"]
    # a thermodynamic scorer can overturn the order
    pl2 = msp.Planner(_fake_generator([]), top_m=2, thermo=lambda t, p, x: 5.0 if "SrO" in p else 0.0)
    assert pl2.plan("SrTiO3")[0].precursors == ["SrO", "TiO2"]


# ---------------------------------------------------------------- the release

DATA = os.environ.get("MSP_LLM_DATA")


@pytest.mark.skipif(not DATA, reason="set MSP_LLM_DATA to the MSP-LLM release (data/ and preds/)")
def test_reproduces_paper_split1():
    te = msp.load_records(f"{DATA}/data/test_dataset_ver1.json")
    paper = {"llama": ([70.75, 85.56, 91.68, 94.97], [6.40, 13.71, 19.20, 26.51], [4.75, 9.69, 13.35, 18.19]),
             "qwen": ([71.02, 85.37, 90.49, 94.06], [7.86, 15.36, 19.65, 26.51], [5.76, 10.79, 13.62, 18.56])}
    for model, (p_pp, p_sop, p_msp) in paper.items():
        load = lambda t: msp.load_predictions(f"{DATA}/preds/{t}_{model}_ver1.jsonl")
        with open(f"{DATA}/data/{model}_ver1_selected_precs.json") as fh:
            top1 = json.load(fh)
        r = msp.evaluate(te, pp=load("pp"), sop=load("sop"), msp=load("msp"), pp_top1=top1)
        for stage, want in [("pp", p_pp), ("sop", p_sop), ("msp", p_msp)]:
            got = [round(100 * r[stage][f"top{k}"]["exact"], 2) for k in (1, 3, 5, 10)]
            assert got == want, (model, stage, got)
    with open(f"{DATA}/data/test_pp_ver1.jsonl") as fh:
        rows = [json.loads(line) for line in fh]
    for rec, row in zip(te, rows):
        assert msp.pp_messages(rec["target"][0]) == row["messages"][:2]
        assert msp.material_group(rec["target"][0]) == ast.literal_eval(row["messages"][2]["content"])[0][0]
