"""Emit exact mean/sd per (model, problem) for Table 2, matching the pstdev convention."""
import collections, json, pathlib, statistics
RES = pathlib.Path(__file__).resolve().parent / "results"
agg = collections.defaultdict(list)
for f in sorted(RES.glob("*.json")):
    try: d = json.loads(f.read_text(encoding="utf-8"))
    except Exception: continue
    if all(k in d for k in ("score","problem","model")):
        agg[(d["model"], d["problem"])].append(d["score"])
MODELS = ["Claude Sonnet 5","Claude Opus 4.8","Gemini 2.5 Flash","Gemini 3 Flash",
          "Qwen2.5-Coder-14B","Qwen3-VL-8B","Llama-3.1-8B","Llama-3.2-3B"]
PROBS = ["A1","B1","B2","B3","C1","C2","D1","D2","D3"]
for m in MODELS:
    print(f"\n{m}")
    for p in PROBS:
        s = agg.get((m,p),[])
        if not s: print(f"  {p}: --"); continue
        mean = statistics.mean(s); sd = statistics.pstdev(s)
        print(f"  {p}: n={len(s)}  {mean:.1f}+-{sd:.1f}  raw={sorted(s)}")
