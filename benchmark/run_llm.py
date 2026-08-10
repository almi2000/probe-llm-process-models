"""Generate process models from an LLM and score them with the PROBE pipeline.

Local (LM Studio) - start the server, load a model, then:
    python run_llm.py --provider lmstudio --model auto --problem all
Cloud (Gemini, key in .env):
    python run_llm.py --provider gemini --model gemini-2.5-pro --problem all --label "Gemini 2.5 Pro"

Saves the generated code, the raw reply and the full L1-L5 record per run to results/.
"""
from __future__ import annotations

import argparse
import datetime
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate  # noqa: E402
import llm  # noqa: E402
from run_candidate import PROBLEMS, load_module  # noqa: E402


def build_prompt(mod):
    if getattr(mod, "KIND", "ode") == "algebraic":
        sig = "def residuals(u, params):"
    else:
        sig = "def rhs(t, y, params):"
    fmt = ("\n\nOUTPUT FORMAT (strict): respond with EXACTLY ONE ```python fenced code block "
           f"containing a single function `{sig}`. No text before or after the code block. "
           "Brief inline comments for your assumptions are allowed inside the function.")
    return mod.PROMPT + fmt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--provider", required=True, choices=list(llm.PROVIDERS))
    ap.add_argument("--model", required=True, help="model id, or 'auto' for the loaded LM Studio model")
    ap.add_argument("--problem", default="all", help="problem id (A1, B1, ...) or 'all'")
    ap.add_argument("--runs", type=int, default=1)
    ap.add_argument("--temperature", type=float, default=0.0)
    ap.add_argument("--label", default=None, help="human label for filenames/records")
    ap.add_argument("--base-url", default=None, help="override server URL (e.g. remote LM Studio)")
    ap.add_argument("--max-tokens", type=int, default=8000)
    ap.add_argument("--thinking", choices=["default", "on", "off"], default="default",
                    help="reasoning-model toggle: force /think, /no_think, or leave the model default")
    args = ap.parse_args()
    thinking = {"default": None, "on": True, "off": False}[args.thinking]

    model = args.model
    if model == "auto":
        ids = [m for m in llm.list_models(args.provider, args.base_url)
               if "embed" not in m.lower()]
        if not ids:
            print("no LLM loaded on the server"); return 1
        model = ids[0]
        print(f"auto-selected model: {model}")
    label = args.label or model

    problems = list(PROBLEMS) if args.problem == "all" else [args.problem]
    out_dir = HERE / "results"; out_dir.mkdir(exist_ok=True)
    cand_dir = out_dir / "candidates"; cand_dir.mkdir(exist_ok=True)
    safe = label.lower().replace(" ", "-").replace("/", "-").replace(".", "").replace(":", "-")

    summary = []
    for pid in problems:
        mod = load_module(PROBLEMS[pid])
        user_prompt = build_prompt(mod)
        for run in range(1, args.runs + 1):
            try:
                raw = llm.generate(args.provider, model, user_prompt, temperature=args.temperature,
                                   max_tokens=args.max_tokens, base_url=args.base_url,
                                   thinking=thinking)
            except Exception as e:
                print(f"[{pid} r{run}] generation FAILED: {e!r}")
                summary.append((pid, run, "ERR"))
                continue
            code = llm.extract_code(raw)
            (cand_dir / f"{pid}_{safe}_r{run}.py").write_text(code, encoding="utf-8")
            res = validate.evaluate(code, mod)
            record = {
                "problem": pid, "model": label, "model_id": model, "provider": args.provider,
                "run": run, "temperature": args.temperature, "thinking": args.thinking,
                "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
                "score": res.score,
                "levels": [{"name": lv.name, "status": lv.status, "detail": lv.detail}
                           for lv in res.levels],
                "error_classes": res.error_classes, "code": code, "raw": raw,
            }
            (out_dir / f"{pid}_{safe}_r{run}.json").write_text(
                json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
            print(f"[{pid} r{run}] {label}: score {res.score}/5  classes={res.error_classes}")
            summary.append((pid, run, res.score))

    print("\n=== summary ===")
    for pid, run, sc in summary:
        print(f"  {pid} r{run}: {sc}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
