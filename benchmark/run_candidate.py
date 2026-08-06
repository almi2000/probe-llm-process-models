"""Evaluate a single LLM-generated candidate model against a benchmark problem.

Usage:
  python run_candidate.py --problem A1 --candidate <file.py> --model "Claude Sonnet 5"

Saves a JSON record (problem, model, timestamp, generated code, score, per-level
results, error classes) to results/ for full traceability, and prints the report.
The generated code is kept verbatim - it is our primary evidence for the RQ2 error analysis.
"""
from __future__ import annotations

import argparse
import datetime
import importlib.util
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate  # noqa: E402

PROBLEMS = {
    "A1": HERE / "reference" / "a1_cstr_isothermal.py",
    "B1": HERE / "reference" / "b1_cstr_nonisothermal.py",
    "B2": HERE / "reference" / "b2_semibatch_varvolume.py",
    "B3": HERE / "reference" / "b3_cstr_secondorder.py",
    "C1": HERE / "reference" / "c1_flash_binary.py",
    "C2": HERE / "reference" / "c2_two_cstr_recycle.py",
    "D1": HERE / "reference" / "d1_pfr_methodoflines.py",
    "D2": HERE / "reference" / "d2_vandevusse_cstr.py",
    "D3": HERE / "reference" / "d3_flash_nrtl.py",
    "E1": HERE / "reference" / "e1_random_network_cstr.py",
}


def load_module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--problem", required=True, choices=sorted(PROBLEMS))
    ap.add_argument("--candidate", required=True, help="path to generated rhs .py")
    ap.add_argument("--model", required=True, help="model label, e.g. 'Claude Opus 4.8'")
    ap.add_argument("--provider", default="claude-code-agent")
    ap.add_argument("--run", type=int, default=1)
    args = ap.parse_args()

    mod = load_module(PROBLEMS[args.problem])
    code = pathlib.Path(args.candidate).read_text(encoding="utf-8")

    res = validate.evaluate(code, mod)
    print(res.report())

    out_dir = HERE / "results"
    out_dir.mkdir(exist_ok=True)
    record = {
        "problem": args.problem,
        "model": args.model,
        "provider": args.provider,
        "run": args.run,
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
        "score": res.score,
        "levels": [{"name": lv.name, "status": lv.status, "detail": lv.detail}
                   for lv in res.levels],
        "error_classes": res.error_classes,
        "code": code,
    }
    safe = args.model.lower().replace(" ", "-").replace("/", "-").replace(".", "")
    out = out_dir / f"{args.problem}_{safe}_r{args.run}.json"
    out.write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nsaved -> {out.relative_to(HERE.parent)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
