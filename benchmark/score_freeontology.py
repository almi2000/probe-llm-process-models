"""Free-ontology probe scorer (Approach A: naming + ordering freed).

In the free-ontology condition the model is NOT given the state-vector order or the parameter key
names. It returns rhs(t, y, params) using its OWN layout, plus a self-description:
    STATE : list of canonical state symbols in the model's chosen order (a permutation of the
            reference STATE_NAMES)
    PMAP  : dict mapping each canonical parameter symbol -> the key the model used in `params`
We deterministically remap the candidate back to the reference contract and run the ordinary PROBE
pipeline (no judge). A missing/incorrect STATE or PMAP simply makes the candidate fail, which is fair.
"""
from __future__ import annotations
import sys, pathlib, json, datetime, re, math
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import validate
from run_candidate import PROBLEMS, load_module

CAND = HERE / "results" / "candidates_free"
OUT = HERE / "results" / "free"
MODELS = {"opus48": ("Claude Opus 4.8", "claude-opus-4-8"),
          "sonnet5": ("Claude Sonnet 5", "claude-sonnet-5")}


def load_free_module(src):
    """exec a candidate that defines rhs, STATE, PMAP; return (rhs, STATE, PMAP) or (None, err)."""
    ns = {"np": np, "numpy": np, "math": math}
    try:
        exec(src, ns)
    except Exception as e:
        return None, f"exec failed: {e!r}"
    rhs = ns.get("rhs")
    STATE = ns.get("STATE")
    PMAP = ns.get("PMAP")
    if not callable(rhs):
        return None, "no callable rhs"
    if not isinstance(STATE, (list, tuple)) or not isinstance(PMAP, dict):
        return None, "missing/invalid STATE or PMAP"
    return (rhs, list(STATE), dict(PMAP)), None


def make_canonical(cand_rhs, STATE, PMAP, ref_state_names, ref_param_keys):
    """Wrap a free-ontology candidate so it accepts reference-ordered y and reference param keys."""
    # validate STATE is a permutation of the reference state names
    if sorted(STATE) != sorted(ref_state_names):
        raise ValueError(f"STATE {STATE} is not a permutation of {ref_state_names}")
    if not all(k in PMAP for k in ref_param_keys):
        missing = [k for k in ref_param_keys if k not in PMAP]
        raise ValueError(f"PMAP missing canonical params {missing}")

    ref_index = {s: i for i, s in enumerate(ref_state_names)}

    def rhs_canon(t, y_ref, params_ref):
        # reference order -> candidate order
        y_cand = [y_ref[ref_index[s]] for s in STATE]
        # canonical param keys -> candidate keys
        params_cand = {PMAP[k]: params_ref[k] for k in ref_param_keys}
        dy_cand = cand_rhs(t, y_cand, params_cand)
        # candidate order -> reference order
        pos = {s: i for i, s in enumerate(STATE)}
        return [dy_cand[pos[s]] for s in ref_state_names]

    return rhs_canon


def score_candidate(src, mod):
    loaded, err = load_free_module(src)
    if err:
        r = validate.Result(problem=getattr(mod, "ID", "?"))
        r.levels.append(validate.Level("L1 syntax", "fail", err))
        r.error_classes.append("syntax")
        return r
    rhs, STATE, PMAP = loaded
    try:
        rhs_canon = make_canonical(rhs, STATE, PMAP, mod.STATE_NAMES, list(mod.PARAM_UNITS))
    except Exception as e:
        r = validate.Result(problem=getattr(mod, "ID", "?"))
        r.levels.append(validate.Level("L1 syntax", "fail", f"remap failed: {e}"))
        r.error_classes.append("structure")
        return r
    return validate.evaluate(rhs_canon, mod)


def _selftest():
    """Sanity: a correctly self-described, permuted+renamed reference must score 5/5."""
    for pid in ("B1", "E1"):
        mod = load_module(PROBLEMS[pid])
        st = list(mod.STATE_NAMES)[::-1]  # reverse the state order
        pk = list(mod.PARAM_UNITS)
        pm = {k: f"my_{k.lower()}" for k in pk}  # rename all params
        # build a free candidate source that reverses state order and uses renamed params
        src = (
            "def rhs(t, y, params):\n"
            f"    ref = load_module_ref()\n"  # placeholder; replaced below
        )
        # simpler: construct a python candidate inline using closures via exec text
        lines = ["import numpy as np", "def rhs(t, y, params):"]
        # y is in candidate (reversed) order; recover canonical then call reference
        lines.append(f"    STATE_local = {st!r}")
        lines.append(f"    PMAP_local = {pm!r}")
        lines.append("    # map candidate -> canonical")
        lines.append(f"    ref_names = {list(mod.STATE_NAMES)!r}")
        lines.append("    pos = {s:i for i,s in enumerate(STATE_local)}")
        lines.append("    y_can = [y[pos[s]] for s in ref_names]")
        lines.append(f"    pk = {pk!r}")
        lines.append("    inv = {v:k for k,v in PMAP_local.items()}")
        lines.append("    p_can = {k: params[PMAP_local[k]] for k in pk}")
        lines.append("    dy_can = _REF(t, y_can, p_can)")
        lines.append("    ip = {s:i for i,s in enumerate(ref_names)}")
        lines.append("    return [dy_can[ip[s]] for s in STATE_local]")
        lines.append(f"STATE = {st!r}")
        lines.append(f"PMAP = {pm!r}")
        src = "\n".join(lines)
        ns = {"np": np, "math": math, "_REF": mod.rhs}
        exec(src, ns)
        rhs_c = make_canonical(ns["rhs"], ns["STATE"], ns["PMAP"], mod.STATE_NAMES, pk)
        res = validate.evaluate(rhs_c, mod)
        print(f"selftest {pid}: score {res.score}/5 (reversed order + renamed params)  {res.error_classes}")


def main():
    if not CAND.exists():
        print("no candidates_free/ yet; running self-test only\n")
        _selftest(); return 0
    pat = re.compile(r"^([A-E]\d)_([a-z0-9]+)_r(\d+)\.py$")
    OUT.mkdir(parents=True, exist_ok=True)
    agg = {}
    for f in sorted(CAND.glob("*.py")):
        m = pat.match(f.name)
        if not m: continue
        pid, tag, run = m.group(1), m.group(2), int(m.group(3))
        if pid not in PROBLEMS or tag not in MODELS: continue
        label, mid = MODELS[tag]
        mod = load_module(PROBLEMS[pid])
        res = score_candidate(f.read_text(encoding="utf-8"), mod)
        rec = {"problem": pid, "model": label, "model_id": mid, "condition": "free-ontology",
               "run": run, "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
               "score": res.score, "error_classes": res.error_classes,
               "code": f.read_text(encoding="utf-8")}
        safe = label.lower().replace(" ", "-").replace(".", "")
        (OUT / f"{pid}_{safe}_r{run}.json").write_text(json.dumps(rec, indent=2, ensure_ascii=False), encoding="utf-8")
        agg.setdefault((label, pid), []).append(res.score)
        print(f"[{pid} {label} r{run}] free-ontology score {res.score}/5  {res.error_classes}")
    print("\n=== free-ontology summary ===")
    for (label, pid), s in sorted(agg.items()):
        print(f"  {label:18} {pid}: {sorted(s)}")
    return 0


if __name__ == "__main__":
    print("=== self-test (remap machinery) ==="); _selftest(); print()
    main()
