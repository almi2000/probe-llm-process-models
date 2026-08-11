"""Score the harmonised n=5 frontier candidates in results/candidates_n5/.

Each candidate file is named {PID}_{modeltag}_r{run}.py and was produced by a
single-turn, no-tool generation (Claude Opus 4.8 / Sonnet 5 via the Claude Code
agent interface). This scores them with the same PROBE pipeline used for every
other model and writes a results/{PID}_{safelabel}_r{run}.json record, so Table 2
is built from mean +/- SD over n=5 for ALL models under one protocol.
"""
from __future__ import annotations

import datetime
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate  # noqa: E402
from run_candidate import PROBLEMS, load_module  # noqa: E402

CAND = HERE / "results" / "candidates_n5"
OUT = HERE / "results"

# model tag in filename -> (human label, pinned model id)
MODELS = {
    "opus48": ("Claude Opus 4.8", "claude-opus-4-8"),
    "sonnet5": ("Claude Sonnet 5", "claude-sonnet-5"),
    "haiku45": ("Claude Haiku 4.5", "claude-haiku-4-5"),
}
PROTOCOL = "single-turn, no tools, no iterative revision (Claude Code agent interface)"


def safe(label: str) -> str:
    return label.lower().replace(" ", "-").replace("/", "-").replace(".", "").replace(":", "-")


def main():
    pat = re.compile(r"^([A-E]\d)_([a-z0-9]+)_r(\d+)\.py$")
    rows = []
    for f in sorted(CAND.glob("*.py")):
        m = pat.match(f.name)
        if not m:
            print(f"skip (name): {f.name}"); continue
        pid, tag, run = m.group(1), m.group(2), int(m.group(3))
        if pid not in PROBLEMS or tag not in MODELS:
            print(f"skip (unknown): {f.name}"); continue
        label, model_id = MODELS[tag]
        mod = load_module(PROBLEMS[pid])
        code = f.read_text(encoding="utf-8")
        res = validate.evaluate(code, mod)
        record = {
            "problem": pid, "model": label, "model_id": model_id,
            "provider": "claude-code-agent", "protocol": PROTOCOL,
            "run": run, "temperature": None,
            "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
            "score": res.score,
            "levels": [{"name": lv.name, "status": lv.status, "detail": lv.detail}
                       for lv in res.levels],
            "error_classes": res.error_classes, "code": code,
        }
        out = OUT / f"{pid}_{safe(label)}_r{run}.json"
        out.write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
        rows.append((label, pid, run, res.score, res.error_classes))
        print(f"[{pid} {label} r{run}] score {res.score}/5  classes={res.error_classes}")

    # compact per (model, problem) summary
    print("\n=== per (model, problem) scores ===")
    agg = {}
    for label, pid, run, sc, _ in rows:
        agg.setdefault((label, pid), []).append(sc)
    for (label, pid), scs in sorted(agg.items()):
        scs_sorted = sorted(scs)
        print(f"  {label:18} {pid}: {scs_sorted}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
