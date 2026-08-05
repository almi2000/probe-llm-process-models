"""Re-score every stored result JSON with the CURRENT validator, in place.

Needed after any validator change (e.g. calling rhs with an ndarray, as solve_ivp does) so
that all models and problems are scored under one identical pipeline version. Reads each record's
stored `code`, re-evaluates against its reference problem, and rewrites score/levels/error_classes.
Everything else in the record (model, provider, temperature, raw, timestamp) is preserved.
"""
from __future__ import annotations
import sys, pathlib, json
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate
from run_candidate import PROBLEMS, load_module

RES = HERE / "results"
_mods = {pid: load_module(p) for pid, p in PROBLEMS.items()}

changed, total = 0, 0
for f in sorted(RES.glob("*.json")):
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except Exception:
        continue
    if not all(k in d for k in ("problem", "code", "score")):
        continue
    pid = d["problem"]
    if pid not in _mods:
        continue
    total += 1
    res = validate.evaluate(d["code"], _mods[pid])
    old = d["score"]
    if (old != res.score) or (d.get("error_classes") != res.error_classes):
        changed += 1
        print(f"  {f.name}: {old} -> {res.score}  classes {d.get('error_classes')} -> {res.error_classes}")
    d["score"] = res.score
    d["levels"] = [{"name": lv.name, "status": lv.status, "detail": lv.detail} for lv in res.levels]
    d["error_classes"] = res.error_classes
    f.write_text(json.dumps(d, indent=2, ensure_ascii=False), encoding="utf-8")

print(f"\nre-scored {total} records; {changed} changed.")
