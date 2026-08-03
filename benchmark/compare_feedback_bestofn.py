"""Best-of-N vs. validation-feedback, at a matched budget of 3 generations.

Best-of-3: three independent C0 samples (from the temp=0.4 variance runs), keep the highest
           score (our validator is the oracle selector).
Feedback : the C2 loop (round 1 = a C0 sample, then up to 2 checker-guided revisions), keep best.

Both spend 3 generations, so the comparison is fair: does feedback beat simply resampling?
"""
from __future__ import annotations

import collections
import json
import pathlib
import statistics

HERE = pathlib.Path(__file__).resolve().parent

c0 = collections.defaultdict(list)
for f in sorted((HERE / "results").glob("*.json")):
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except Exception:
        continue
    if all(k in d for k in ("score", "problem", "model")):
        c0[(d["model"], d["problem"])].append(d["score"])

fb = {}
for f in sorted((HERE / "results" / "feedback").glob("*.json")):
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except Exception:
        continue
    fb[(d["model"], d["problem"])] = d["scores"]

# Only models with a complete temp=0.4 feedback set (n>=5 C0 samples available).
MODELS = ["Qwen2.5-Coder-14B", "Qwen3-VL-8B", "Llama-3.1-8B"]
PROBS = ["A1", "B1", "B2", "B3", "C1", "C2"]

print(f"{'model':20} {'prob':4} {'C0 mean':>8} {'best-of-3':>10} {'feedback':>9} {'d(fb-bo3)':>10}")
print("-" * 66)
bo3_all, fb_all = [], []
wins = {"fb>bo3": 0, "fb<bo3": 0, "eq": 0}
for m in MODELS:
    for p in PROBS:
        c = c0.get((m, p), [])
        if len(c) < 3 or (m, p) not in fb:
            continue
        mean = statistics.mean(c)
        bo3 = max(c[:3])
        fbbest = max(fb[(m, p)])
        delta = fbbest - bo3
        bo3_all.append(bo3)
        fb_all.append(fbbest)
        wins["fb>bo3" if delta > 0 else "fb<bo3" if delta < 0 else "eq"] += 1
        print(f"{m:20} {p:4} {mean:8.1f} {bo3:10d} {fbbest:9d} {delta:+10d}")

print("-" * 66)
print(f"mean best-of-3 = {statistics.mean(bo3_all):.2f}   "
      f"mean feedback-best = {statistics.mean(fb_all):.2f}   (n={len(bo3_all)} cells)")
print(f"feedback beats best-of-3: {wins['fb>bo3']}   tie: {wins['eq']}   "
      f"best-of-3 beats feedback: {wins['fb<bo3']}")
