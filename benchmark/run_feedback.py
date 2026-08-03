"""C2 validation-feedback experiment: run the loop and report the score trajectory.

  python run_feedback.py --provider lmstudio --base-url http://192.168.1.124:1234/v1 \
      --model qwen2.5-coder-14b-instruct --problem all --rounds 3 --label "Qwen2.5-Coder-14B"
"""
from __future__ import annotations

import argparse
import datetime
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import llm  # noqa: E402
import feedback  # noqa: E402
from run_candidate import PROBLEMS, load_module  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--provider", required=True, choices=list(llm.PROVIDERS))
    ap.add_argument("--model", required=True)
    ap.add_argument("--problem", default="all")
    ap.add_argument("--base-url", default=None)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--temperature", type=float, default=0.0)
    ap.add_argument("--max-tokens", type=int, default=8000)
    ap.add_argument("--label", default=None)
    args = ap.parse_args()

    label = args.label or args.model
    problems = list(PROBLEMS) if args.problem == "all" else [args.problem]
    out = HERE / "results" / "feedback"; out.mkdir(parents=True, exist_ok=True)
    safe = label.lower().replace(" ", "-").replace("/", "-").replace(".", "").replace(":", "-")

    summary = []
    for pid in problems:
        mod = load_module(PROBLEMS[pid])
        try:
            traj = feedback.run_loop(args.provider, args.model, mod, base_url=args.base_url,
                                     max_rounds=args.rounds, temperature=args.temperature,
                                     max_tokens=args.max_tokens)
        except Exception as e:
            print(f"[{pid}] loop FAILED: {e!r}")
            summary.append((pid, "ERR", "ERR"))
            continue
        scores = [t["score"] for t in traj]
        print(f"[{pid}] {label}: {scores}  ({len(traj)} rounds)")
        rec = {"problem": pid, "model": label, "model_id": args.model, "provider": args.provider,
               "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
               "rounds": len(traj), "scores": scores, "trajectory": traj}
        (out / f"{pid}_{safe}.json").write_text(
            json.dumps(rec, indent=2, ensure_ascii=False), encoding="utf-8")
        summary.append((pid, scores[0], max(scores)))

    print("\n=== C2 feedback: round-1 -> best ===")
    for pid, s0, best in summary:
        print(f"  {pid}: {s0} -> {best}" if s0 != "ERR" else f"  {pid}: ERR")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
