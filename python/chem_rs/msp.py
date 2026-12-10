"""MSP-LLM toolkit: two-stage synthesis planning with the CPU work in Rust.

MSP-LLM (Noh et al., arXiv 2602.07543) fine-tunes LoRA adapters on Llama 3.1
8B Instruct for precursor prediction (PP) and synthesis-operation prediction
(SOP) of inorganic solid-state reactions. Generation stays in PyTorch
(``transformers`` and ``peft`` are imported only when :class:`Planner` loads
a model). Everything around the model runs in Rust here, and none of it
needs pymatgen:

* ``pp_prompt``, ``sop_prompt``, ``pp_messages``, ``sop_messages``: the
  prompts, byte-identical to the training data, so the published adapters see
  exactly what they were trained on.
* ``parse_output``, ``parse_outputs``: a tolerant reader of the Python-list
  answers (truncated output is closed and flagged), with the group, type and
  operation vocabularies and the formula grammar checked.
* ``reduced_key``: formula normalisation with the same equality as
  pymatgen's ``Composition.reduced_formula`` (``Sr3Sm(PO4)3`` equals
  ``Sr6Sm2P6O24``).
* ``evaluate``, ``eval_pp``, ``eval_sop``, ``eval_msp``, ``eval_msp_relaxed``:
  the paper's metrics. They reproduce its Split 1 tables exactly from the
  released predictions, about 25 times faster than the pymatgen-based scorer.
* ``coverage``, ``mass_balance``, ``check_precursor_sets``: chemistry checks
  on a precursor set (every source element supplied, positive amounts that
  balance the metals, metalloids, P, S and Se).
* ``rerank_beams``: merges beam entries that name the same precursor set and
  optionally moves sets that fail the checks down.
* :class:`FrequencyBaseline`: the lookup-table baseline the paper does not
  report.
* ``split_records``, ``audit_split``: group-aware splits (by formula text,
  reduced formula or chemical system) and a leakage audit.
* :class:`Planner`: PP beam, checks, SOP on the best few precursor sets, and
  routes ranked by joint beam probability, with an optional thermodynamic
  scorer.

The adapters (``HeewoongNoh/Llama-3.1-8B-MSP-LLM-adapters``) are downloaded
from the Hugging Face Hub at run time and are not part of chem-rs. They are
derivatives of Llama 3.1 and fall under the Llama 3.1 Community License
("Built with Llama"); the base model is gated, so accept its licence on the
Hub first.
"""
from __future__ import annotations

import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from itertools import product
from typing import Callable, Iterable, Sequence

import numpy as np

from ._core import msp as _rs

__all__ = [
    "SYSTEM_PROMPT", "OPERATIONS", "GROUPS", "TYPE_ORDER", "BASE_MODEL", "ADAPTER_REPO",
    "reduced_key", "reduced_keys", "composition", "is_valid_formula", "chemical_system",
    "material_group", "material_groups", "precursor_type", "types_present",
    "pp_prompt", "sop_prompt", "context_text", "pp_messages", "sop_messages",
    "parse_output", "parse_outputs", "parse_slot", "normalize_operation", "as_item",
    "coverage", "mass_balance", "check_precursor_sets",
    "ned_similarity", "lcs_f1", "multiset_f1", "set_f1", "element_f1",
    "eval_pp", "eval_sop", "eval_msp", "eval_msp_relaxed", "evaluate", "top1_precursors",
    "load_records", "load_predictions", "rerank_beams",
    "FrequencyBaseline", "group_keys", "group_split", "split_records", "audit_split",
    "Route", "Planner", "HFGenerator",
]

SYSTEM_PROMPT = _rs.SYSTEM_PROMPT
OPERATIONS = tuple(_rs.OPERATIONS)
GROUPS = tuple(_rs.GROUPS)
TYPE_ORDER = tuple(_rs.TYPE_ORDER)
BASE_MODEL = "meta-llama/Meta-Llama-3.1-8B-Instruct"
ADAPTER_REPO = "HeewoongNoh/Llama-3.1-8B-MSP-LLM-adapters"
KS = (1, 3, 5, 10)

reduced_key = _rs.reduced_key
reduced_keys = _rs.reduced_keys
composition = _rs.composition
is_valid_formula = _rs.is_valid_formula
chemical_system = _rs.chemical_system
material_group = _rs.material_group
material_groups = _rs.material_groups
precursor_type = _rs.precursor_type
types_present = _rs.types_present
pp_prompt = _rs.pp_prompt
sop_prompt = _rs.sop_prompt
context_text = _rs.context_text
parse_output = _rs.parse_output
parse_outputs = _rs.parse_outputs
parse_slot = _rs.parse_slot
normalize_operation = _rs.normalize_operation
coverage = _rs.coverage
mass_balance = _rs.mass_balance
check_precursor_sets = _rs.check_precursor_sets
ned_similarity = _rs.ned_similarity
lcs_f1 = _rs.lcs_f1
multiset_f1 = _rs.multiset_f1
set_f1 = _rs.set_f1
element_f1 = _rs.element_f1
group_keys = _rs.group_keys
group_split = _rs.group_split


# ---------------------------------------------------------------- prompts

def pp_messages(formula: str) -> list[dict]:
    """Chat messages for the PP adapter (system + user)."""
    return [{"role": "system", "content": SYSTEM_PROMPT}, {"role": "user", "content": pp_prompt(formula)}]


def sop_messages(formula: str, precursors: Sequence[str], context: str | None = None) -> list[dict]:
    """Chat messages for the SOP adapter. Leave ``context`` as None for the
    published ``sop/`` adapter, which was trained without synthesis context."""
    return [{"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": sop_prompt(formula, list(precursors), context)}]


def as_item(candidate: dict, sop: bool) -> list[str]:
    """A parsed candidate written back as the slot strings of the released
    prediction files (what ``eval_*`` take)."""
    g = _rs.py_list([candidate["material_group"]])
    p = _rs.py_list(list(candidate["precursors"]))
    if not sop:
        return [g, p]
    return [g, _rs.py_list(list(candidate["precursor_types"])), p, _rs.py_list(list(candidate["operations"]))]


# ---------------------------------------------------------------- data files

def _target(r) -> str:
    t = r["target"] if isinstance(r, dict) else r
    return t[0] if isinstance(t, (list, tuple)) else t


def load_records(path: str) -> list[dict]:
    """A dataset file of the MSP-LLM release (``*_dataset_ver1.json``):
    records with ``target``, ``precursors`` and ``synthesis_operation``."""
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def load_predictions(path: str) -> list[list[list[str]]]:
    """A released prediction file (jsonl): one beam per line, each beam a
    list of items and each item a list of slot strings."""
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                r = json.loads(line)
                out.append(r["predictions"] if "predictions" in r else [r["prediction"]])
    return out


def top1_precursors(pp_beams) -> list[list[str]]:
    """The first candidate's precursor list from each PP beam (what the paper
    feeds into the MSP stage)."""
    out = []
    for beam in pp_beams:
        it = beam[0] if beam else []
        out.append(parse_slot(it[2] if len(it) >= 3 else it[1]) if len(it) >= 2 else [])
    return out


def eval_pp(gt_precursors, pp_beams, ks=KS) -> dict:
    """Top-K exact match of precursor sets, compared by reduced formula."""
    return _rs.eval_pp([list(g) for g in gt_precursors], pp_beams, list(ks))


def eval_sop(gt_operations, sop_beams, ks=KS) -> dict:
    """Top-K exact match and best-of-K NED, LCS-F1 and multiset F1 of
    operation sequences."""
    return _rs.eval_sop([list(g) for g in gt_operations], sop_beams, list(ks))


def eval_msp(gt_precursors, gt_operations, pp_top1, msp_beams, ks=KS) -> dict:
    """End-to-end exact match: PP top-1 right and an operation sequence in
    the top K right."""
    return _rs.eval_msp([list(g) for g in gt_precursors], [list(g) for g in gt_operations],
                        [list(p) for p in pp_top1], msp_beams, list(ks))


def eval_msp_relaxed(targets, gt_precursors, gt_operations, pp_top1, msp_beams, ks=KS,
                     pp=("exact", 1.0), op=("exact", 1.0)):
    """Relaxed MSP (paper Appendix E.5): ``pp`` is ("exact" | "set_f1" |
    "elem_f1", threshold) and ``op`` ("exact" | "ned" | "lcs" | "f1",
    threshold). Returns (rate per K, share of targets passing the PP test)."""
    return _rs.eval_msp_relaxed(list(targets), [list(g) for g in gt_precursors], [list(g) for g in gt_operations],
                                [list(p) for p in pp_top1], msp_beams, list(ks), tuple(pp), tuple(op))


def evaluate(records, pp=None, sop=None, msp=None, pp_top1=None, ks=KS) -> dict:
    """Score released-format beams against dataset records.

    ``pp``, ``sop`` and ``msp`` are lists of beams (see
    :func:`load_predictions`), one beam per record in the same order. An
    empty beam indicates a missing prediction for that record. The MSP stage
    needs the precursors it was conditioned on: ``pp_top1``, or the first PP
    candidates if ``pp`` is given.
    """
    records = list(records)
    ks = tuple(ks)
    gt_prec = [list(r["precursors"]) for r in records]
    gt_ops = [list(r["synthesis_operation"]) for r in records]
    out = {}
    if pp is not None:
        out["pp"] = eval_pp(gt_prec, pp, ks)
    if sop is not None:
        out["sop"] = eval_sop(gt_ops, sop, ks)
    if msp is not None:
        if pp_top1 is None:
            if pp is None:
                raise ValueError("MSP scoring needs pp_top1 or the PP beams")
            pp_top1 = top1_precursors(pp)
        out["msp"] = eval_msp(gt_prec, gt_ops, pp_top1, msp, ks)
    return out


def _set_key(precursors) -> frozenset | None:
    if not precursors:
        return None
    return frozenset(k for k in reduced_keys(list(precursors)))


def rerank_beams(targets, pp_beams, dedup=True, require_balance=False):
    """Clean released-format PP beams.

    ``dedup`` keeps only the first item for each precursor set (compared by
    reduced formula), which frees beam slots: about a third of the released
    Llama beams name some set twice. ``require_balance`` moves sets that do
    not cover and balance the target's source elements behind the others,
    keeping beam order within each part.
    """
    out = []
    for t, beam in zip(targets, pp_beams):
        sets = [parse_slot(it[2] if len(it) >= 3 else it[1]) if len(it) >= 2 else [] for it in beam]
        keep = list(range(len(beam)))
        if dedup:
            seen, keep = set(), []
            for i, s in enumerate(sets):
                k = _set_key(s)
                if k is not None and k in seen:
                    continue
                seen.add(k)
                keep.append(i)
        if require_balance:
            ok = check_precursor_sets([t] * len(keep), [sets[i] for i in keep])
            keep = [i for i, c in zip(keep, ok) if c[2]] + [i for i, c in zip(keep, ok) if not c[2]]
        out.append([beam[i] for i in keep])
    return out


# ---------------------------------------------------------------- baseline

def _source_elements(formula: str) -> list[str]:
    try:
        return sorted(coverage(formula, [])[0])
    except ValueError:
        return []


class FrequencyBaseline:
    """Lookup-table baseline for PP and SOP.

    PP: for every source element of the target, the precursors most often
    used for that element in training (``per_element`` of them); candidate
    sets are the combinations ranked by the product of their relative
    frequencies. SOP: the most frequent training operation sequences among
    records whose precursors have the same set of precursor types, topped up
    with the overall most frequent sequences.

    On the paper's Split 1 it scores PP top-1 63.25% (MSP-LLM 70.75%) and
    SOP top-10 exact 25.05% (MSP-LLM 26.51%).
    """

    def __init__(self, per_element: int = 4):
        self.per_element = per_element
        self._per_el: dict[str, Counter] = defaultdict(Counter)
        self._by_types: dict[tuple, Counter] = defaultdict(Counter)
        self._overall: Counter = Counter()

    def fit(self, records) -> "FrequencyBaseline":
        elems: dict[str, set] = {}
        for r in records:
            for e in _source_elements(_target(r)):
                for p in r["precursors"]:
                    if p not in elems:
                        try:
                            elems[p] = {s for s, _ in composition(p)}
                        except ValueError:
                            elems[p] = set()
                    if e in elems[p]:
                        self._per_el[e][p] += 1
            seq = tuple(r["synthesis_operation"])
            self._by_types[tuple(types_present(list(r["precursors"])))][seq] += 1
            self._overall[seq] += 1
        return self

    def predict_precursors(self, formula: str, k: int = 10) -> list[list[str]]:
        opts = []
        for e in _source_elements(formula):
            c = self._per_el.get(e)
            if not c:
                return []
            tot = sum(c.values())
            opts.append([(p, n / tot) for p, n in c.most_common(self.per_element)])
        if not opts:
            return []
        combos = []
        for choice in product(*opts):
            s = tuple(sorted({p for p, _ in choice}))
            combos.append((math.prod(w for _, w in choice), s))
        out, seen = [], set()
        for _, s in sorted(combos, reverse=True):
            if s not in seen:
                seen.add(s)
                out.append(list(s))
                if len(out) == k:
                    break
        return out

    def predict_operations(self, precursors: Sequence[str], k: int = 10) -> list[list[str]]:
        c = self._by_types.get(tuple(types_present(list(precursors)))) or self._overall
        seqs = [list(s) for s, _ in c.most_common(k)]
        for s, _ in self._overall.most_common(k):
            if len(seqs) >= k:
                break
            if list(s) not in seqs:
                seqs.append(list(s))
        return seqs

    def pp_beams(self, formulas, k: int = 10):
        """PP predictions in the released format, for :func:`evaluate`."""
        return [[["['other']", _rs.py_list(s)] for s in self.predict_precursors(f, k)] for f in formulas]

    def sop_beams(self, precursor_sets, k: int = 10):
        """SOP predictions in the released format, for :func:`evaluate`."""
        return [[["['other']", "['other']", _rs.py_list(list(p)), _rs.py_list(s)]
                 for s in self.predict_operations(p, k)] for p in precursor_sets]


# ---------------------------------------------------------------- splits

def split_records(records, by: str = "chemical_system", frac_valid: float = 0.1, frac_test: float = 0.1,
                  seed: int = 42):
    """(train, valid, test) with no group on two sides. ``by`` is "formula"
    (the paper's target-disjoint Split 2), "reduced" or "chemical_system"."""
    records = list(records)
    part = group_split(group_keys([_target(r) for r in records], by), frac_valid, frac_test, seed)
    return tuple([r for r, p in zip(records, part) if p == i] for i in range(3))


def audit_split(train, test) -> dict:
    """How close each test target is to the training targets.

    Accepts records or formula strings. Returns the shares of test targets
    whose exact text, reduced formula or chemical system occurs in training,
    the nearest-neighbour L1 distance between atomic fractions (median and
    share below 0.05) and the per-target arrays.
    """
    tr = [_target(r) for r in train]
    te = [_target(r) for r in test]
    rows = _rs.audit(tr, te)
    n = max(len(rows), 1)
    l1 = np.array([r[3] for r in rows], dtype=float)
    return {
        "n": len(rows),
        "same_text": sum(r[0] for r in rows) / n,
        "same_reduced": sum(r[1] for r in rows) / n,
        "same_chemical_system": sum(r[2] for r in rows) / n,
        "nearest_l1_median": float(np.median(l1)) if len(rows) else float("nan"),
        "nearest_l1_below_0.05": float((l1 < 0.05).mean()) if len(rows) else float("nan"),
        "nearest_l1": l1,
        "nearest_index": np.array([r[4] for r in rows], dtype=np.int64),
    }


# ---------------------------------------------------------------- planner

def _log_posterior(scores: Sequence[float]) -> list[float]:
    """Beam scores to log shares of the beam's total probability."""
    if not scores:
        return []
    m = max(scores)
    lse = m + math.log(sum(math.exp(s - m) for s in scores))
    return [s - lse for s in scores]


def _logaddexp(a: float, b: float) -> float:
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))


@dataclass
class Route:
    """One synthesis route: a precursor set and an operation sequence.

    ``score`` is ``pp_score + sop_score`` plus ``thermo_weight * thermo_score``
    when a thermodynamic scorer is set. The two beam scores are log shares
    of their beam's probability, with entries that name the same precursor
    set or the same operation sequence merged.
    """
    precursors: list[str]
    operations: list[str]
    material_group: str
    precursor_types: list[str]
    amounts: list[float] | None
    pp_score: float
    sop_score: float
    thermo_score: float | None = None
    score: float = 0.0
    issues: list[str] = field(default_factory=list)


Generator = Callable[[str, list, int, int], list]
"""``generate(task, messages, n, max_new_tokens) -> [(text, score), ...]``,
``task`` being "pp" or "sop" and ``score`` the beam's log score."""


class Planner:
    """Two-stage planner around a generator (the adapters, or any stand-in).

    1. PP: ``n_pp`` beams for the target, parsed and checked; entries naming
       the same set (by reduced formula) are merged.
    2. The ``top_m`` best sets that cover and balance the target's source
       elements (all well-formed sets if none balance; set
       ``require_balance=False`` to skip the balance test) go to SOP.
    3. SOP: ``n_sop`` beams per set; the precursors the SOP answer repeats are
       checked against the set it was given.
    4. Routes are ranked by joint score. ``thermo(target, precursors, amounts)``
       may return a score per set (higher is better, e.g. minus the reaction
       energy per atom), added with weight ``thermo_weight``; None skips it.

    ``Planner.from_pretrained()`` loads the published adapters (needs a GPU,
    ``transformers``, ``peft``, ``bitsandbytes`` and access to the gated base
    model). The default generation settings are those of the paper: beam
    search with 10 beams, 128 new tokens for PP and 256 for SOP.
    """

    def __init__(self, generate: Generator, n_pp: int = 10, n_sop: int = 10, top_m: int = 3,
                 require_balance: bool = True, thermo: Callable | None = None, thermo_weight: float = 1.0,
                 max_new_tokens: tuple[int, int] = (128, 256)):
        self.generate = generate
        self.n_pp, self.n_sop, self.top_m = n_pp, n_sop, top_m
        self.require_balance = require_balance
        self.thermo, self.thermo_weight = thermo, thermo_weight
        self.max_new_tokens = max_new_tokens

    @classmethod
    def from_pretrained(cls, base_model: str = BASE_MODEL, adapters: str = ADAPTER_REPO, revision: str | None = None,
                        load_in_4bit: bool = True, device_map="auto", token=None, **kwargs) -> "Planner":
        return cls(HFGenerator(base_model, adapters, revision=revision, load_in_4bit=load_in_4bit,
                               device_map=device_map, token=token), **kwargs)

    def precursors(self, formula: str, n: int | None = None) -> list[dict]:
        """Distinct PP candidates, best first, each with its merged score,
        the beam entries it came from and the chemistry checks."""
        out = self.generate("pp", pp_messages(formula), n or self.n_pp, self.max_new_tokens[0])
        texts = [t for t, _ in out]
        post = _log_posterior([float(s) for _, s in out])
        merged: dict = {}
        order = []
        for text, cand, lp in zip(texts, parse_outputs(texts, False), post):
            if cand is None:
                cand = {"material_group": "", "precursor_types": [], "precursors": [], "operations": [],
                        "repaired": False, "issues": ["no list in the output"]}
            key = _set_key(cand["precursors"]) if not cand["issues"] else ("bad", len(order))
            if key in merged:
                merged[key]["score"] = _logaddexp(merged[key]["score"], lp)
                merged[key]["count"] += 1
                continue
            cand = dict(cand, score=lp, count=1, text=text)
            merged[key] = cand
            order.append(key)
        cands = [merged[k] for k in order]
        good = [c for c in cands if not c["issues"]]
        if good:
            checks = check_precursor_sets([formula] * len(good), [c["precursors"] for c in good])
            for c, (parses, covers, balances) in zip(good, checks):
                c["covers"], c["balances"] = covers, balances
                c["amounts"] = mass_balance(formula, c["precursors"]) if balances else None
        for c in cands:
            c.setdefault("covers", False)
            c.setdefault("balances", False)
            c.setdefault("amounts", None)
        cands.sort(key=lambda c: -c["score"])
        return cands

    def operations(self, formula: str, precursors: Sequence[str], n: int | None = None,
                   context: str | None = None) -> list[dict]:
        """Distinct SOP candidates for one precursor set, best first."""
        precursors = list(precursors)
        out = self.generate("sop", sop_messages(formula, precursors, context), n or self.n_sop,
                            self.max_new_tokens[1])
        texts = [t for t, _ in out]
        post = _log_posterior([float(s) for _, s in out])
        want = _set_key(precursors)
        merged: dict = {}
        order = []
        for text, cand, lp in zip(texts, parse_outputs(texts, True), post):
            if cand is None or not cand["operations"]:
                continue
            key = tuple(cand["operations"])
            if key in merged:
                merged[key]["score"] = _logaddexp(merged[key]["score"], lp)
                merged[key]["count"] += 1
                continue
            issues = list(cand["issues"])
            if cand["precursors"] and _set_key(cand["precursors"]) != want:
                issues.append("SOP answer repeats different precursors")
            merged[key] = dict(cand, score=lp, count=1, text=text, issues=issues)
            order.append(key)
        cands = [merged[k] for k in order]
        cands.sort(key=lambda c: -c["score"])
        return cands

    def plan(self, formula: str, context: str | None = None) -> list[Route]:
        """Ranked routes for one target."""
        pp = self.precursors(formula)
        good = [c for c in pp if not c["issues"]]
        chosen = [c for c in good if (c["balances"] if self.require_balance else c["covers"])]
        fallback = not chosen
        if fallback:
            chosen = good
        routes = []
        for c in chosen[: self.top_m]:
            t = None
            if self.thermo is not None:
                t = self.thermo(formula, list(c["precursors"]), c["amounts"])
            for s in self.operations(formula, c["precursors"], context=context):
                issues = list(s["issues"])
                if fallback:
                    issues.append("no candidate set balanced the source elements")
                score = c["score"] + s["score"] + (self.thermo_weight * t if t is not None else 0.0)
                routes.append(Route(list(c["precursors"]), list(s["operations"]), c["material_group"],
                                    list(s["precursor_types"]), c["amounts"], c["score"], s["score"], t, score,
                                    issues))
        routes.sort(key=lambda r: -r.score)
        return routes

    def plan_many(self, formulas: Iterable[str], context: Sequence[str | None] | None = None) -> list[list[Route]]:
        formulas = list(formulas)
        ctx = list(context) if context is not None else [None] * len(formulas)
        return [self.plan(f, c) for f, c in zip(formulas, ctx)]


class HFGenerator:
    """The published adapters on the Llama 3.1 8B Instruct base, as a
    :class:`Planner` generator.

    Mirrors the paper's inference: base model in 4-bit NF4 with double
    quantisation, chat template with the generation prompt, the rendered
    prompt tokenised with the tokenizer's defaults (as in training), greedy
    beam search with ``n`` beams returning ``n`` sequences, and the
    end-of-turn token as EOS. Scores are the beams' length-normalised log
    probabilities (``sequences_scores``).
    """

    def __init__(self, base_model: str = BASE_MODEL, adapters: str = ADAPTER_REPO, revision: str | None = None,
                 load_in_4bit: bool = True, device_map="auto", token=None):
        try:
            import torch
            from peft import PeftModel
            from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig
        except ImportError as e:  # pragma: no cover - optional dependency
            raise ImportError("Planner.from_pretrained needs torch, transformers, peft and bitsandbytes "
                              "(pip install 'chem-rs[msp]')") from e
        self._torch = torch
        bf16 = torch.cuda.is_available() and torch.cuda.is_bf16_supported()
        dtype = torch.bfloat16 if bf16 else torch.float16
        self.tok = AutoTokenizer.from_pretrained(base_model, token=token)
        if self.tok.pad_token is None:
            self.tok.pad_token = self.tok.eos_token
        quant = None
        if load_in_4bit:
            quant = BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_use_double_quant=True, bnb_4bit_quant_type="nf4",
                                       bnb_4bit_compute_dtype=dtype)
        base = AutoModelForCausalLM.from_pretrained(base_model, quantization_config=quant, dtype=dtype,
                                                    device_map=device_map, low_cpu_mem_usage=True, token=token)
        hub = {"revision": revision, "token": token}
        self.model = PeftModel.from_pretrained(base, adapters, subfolder="pp", adapter_name="pp", **hub)
        self.model.load_adapter(adapters, adapter_name="sop", subfolder="sop", **hub)
        self.model.eval()

    def __call__(self, task: str, messages: list, n: int, max_new_tokens: int) -> list:
        torch = self._torch
        self.model.set_adapter(task)
        prompt = self.tok.apply_chat_template(messages, add_generation_prompt=True, tokenize=False)
        enc = self.tok(prompt, return_tensors="pt").to(self.model.device)
        start = enc["input_ids"].shape[1]
        with torch.no_grad():
            out = self.model.generate(**enc, max_new_tokens=max_new_tokens, do_sample=False, num_beams=n,
                                      num_return_sequences=n, eos_token_id=self.tok.eos_token_id,
                                      pad_token_id=self.tok.pad_token_id, return_dict_in_generate=True,
                                      output_scores=True)
        scores = out.sequences_scores.tolist() if getattr(out, "sequences_scores", None) is not None else [0.0] * n
        texts = [self.tok.decode(s[start:], skip_special_tokens=True) for s in out.sequences]
        return list(zip(texts, scores))
