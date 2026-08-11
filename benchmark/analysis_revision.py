"""Revision analyses for the PROBE manuscript (reviewer response):
  (1) Wilcoxon signed-rank test: best-of-3 resampling vs. validation-feedback at matched budget.
  (2) Error-class frequency table across all runs (frontier vs. local).
"""
from __future__ import annotations
import collections, json, pathlib, statistics, itertools

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"

FRONTIER = {"Claude Opus 4.8", "Claude Sonnet 5", "Claude Haiku 4.5",
            "Gemini 2.5 Flash", "Gemini 3 Flash"}

# ---------- load ----------
c0 = collections.defaultdict(list)          # (model, problem) -> [scores]  (temp=0.4 C0 samples)
err = collections.Counter()                 # error_class -> count (all runs)
err_frontier = collections.Counter()
err_local = collections.Counter()
runs_by_tier = collections.Counter()
for f in sorted(RES.glob("*.json")):
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except Exception:
        continue
    if not all(k in d for k in ("score", "problem", "model")):
        continue
    model = d["model"]
    c0[(model, d["problem"])].append(d["score"])
    tier = "frontier" if model in FRONTIER else "local"
    runs_by_tier[tier] += 1
    for e in d.get("error_classes", []) or []:
        err[e] += 1
        (err_frontier if model in FRONTIER else err_local)[e] += 1

fb = {}                                      # (model, problem) -> [feedback scores]
for f in sorted((RES / "feedback").glob("*.json")):
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except Exception:
        continue
    fb[(d["model"], d["problem"])] = d["scores"]

# ---------- (1) Wilcoxon: best-of-3 resampling vs feedback-best ----------
# Best-of-3 resampling is scored as the UNBIASED expectation over all C(5,3) subsets of the five
# C0 samples (rather than an arbitrary r1-3 pick), matched against the feedback-loop best. The paired
# Wilcoxon signed-rank test uses the EXACT distribution (small n), not the normal approximation.
MODELS = ["Qwen2.5-Coder-14B", "Qwen3-VL-8B", "Llama-3.1-8B"]
PROBS = ["A1", "B1", "B2", "B3", "C1", "C2"]


def expected_best_of_k(scores, k=3):
    subs = list(itertools.combinations(scores, k))
    return sum(max(s) for s in subs) / len(subs)


bo3, fbb = [], []
for m in MODELS:
    for p in PROBS:
        c = c0.get((m, p), [])
        if len(c) < 3 or (m, p) not in fb:
            continue
        bo3.append(expected_best_of_k(c, 3) if len(c) >= 3 else max(c))
        fbb.append(max(fb[(m, p)]))

print("=== (1) Best-of-3 resampling vs feedback-best (matched 3-generation budget) ===")
print(f"n paired cells         : {len(bo3)}")
print(f"mean best-of-3 (E over C(5,3)) : {statistics.mean(bo3):.3f}")
print(f"mean feedback-best            : {statistics.mean(fbb):.3f}")
diffs = [f - b for f, b in zip(fbb, bo3)]
print(f"mean diff (fb - bo3)   : {statistics.mean(diffs):+.3f}")
print(f"wins fb>bo3 / tie / bo3>fb : "
      f"{sum(d>0 for d in diffs)} / {sum(d==0 for d in diffs)} / {sum(d<0 for d in diffs)}")
try:
    from scipy.stats import wilcoxon
    nz = [d for d in diffs if d != 0]
    if nz:
        r_ex = wilcoxon(fbb, bo3, zero_method="wilcox", alternative="two-sided", method="exact")
        r_ap = wilcoxon(fbb, bo3, zero_method="wilcox", alternative="two-sided", method="approx")
        print(f"Wilcoxon signed-rank   : W={r_ex.statistic:.1f}, p={r_ex.pvalue:.3f} (exact); "
              f"p={r_ap.pvalue:.3f} (normal approx.)  [non-tied pairs={len(nz)}; two-sided]")
    else:
        print("Wilcoxon signed-rank   : all differences zero -> no test (identical)")
except Exception as e:
    print(f"Wilcoxon unavailable: {e!r}")

# ---------- (2) Error-class frequency ----------
print("\n=== (2) Error-class frequency (count of runs flagging each class) ===")
print(f"total scored runs: {sum(runs_by_tier.values())}  "
      f"(frontier={runs_by_tier['frontier']}, local={runs_by_tier['local']})")
print(f"{'class':22} {'all':>5} {'frontier':>9} {'local':>6}")
for cls, n in err.most_common():
    print(f"{cls:22} {n:5d} {err_frontier[cls]:9d} {err_local[cls]:6d}")
