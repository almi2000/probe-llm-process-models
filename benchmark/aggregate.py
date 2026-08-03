"""Aggregate C0 run records (results/*.json) into per-(model, problem) score statistics.

  python aggregate.py            # summarise every record in results/
"""
from __future__ import annotations

import collections
import json
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent

recs = []
for f in sorted((HERE / "results").glob("*.json")):
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except Exception:
        continue
    if all(k in d for k in ("score", "problem", "model")):
        recs.append(d)

by = collections.defaultdict(list)
for d in recs:
    by[(d["model"], d["problem"])].append(d["score"])

models = sorted({d["model"] for d in recs})
problems = sorted({d["problem"] for d in recs})


def cell(scores):
    if not scores:
        return "  -  "
    m = statistics.mean(scores)
    s = statistics.pstdev(scores) if len(scores) > 1 else 0.0
    return f"{m:.1f}±{s:.1f}"


print("Mean score ± sd per (problem × model)\n")
print(f"{'problem':8}" + "".join(f"{m[:18]:>19}" for m in models))
for p in problems:
    print(f"{p:8}" + "".join(f"{cell(by.get((m, p), [])):>19}" for m in models))

print("\nn runs per (model, problem):")
for m in models:
    print(f"  {m}: " + ", ".join(f"{p}={len(by.get((m, p), []))}" for p in problems))

print("\nraw score lists:")
for m in models:
    for p in problems:
        sc = by.get((m, p), [])
        if sc:
            print(f"  {m:24} {p}: {sc}")
