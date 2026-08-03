"""C2 - validation-feedback loop.

Iteratively feeds the pipeline's failures back to the model and re-generates. The feedback
is derived ONLY from the executable checks (units, conservation, limits, ...), never from the
reference equations - so this measures whether physics feedback helps, not answer-leaking.
"""
from __future__ import annotations

import validate
import llm
from run_llm import build_prompt


def build_feedback(res, mod):
    failed = [lv for lv in res.levels if lv.status == "fail"]
    lines = [f"Your function was checked automatically and scored {res.score}/5 - not yet "
             "correct. The checks (not a human, not the reference solution) found:"]
    for lv in failed:
        lines.append(f"  - {lv.name}: {lv.detail}")

    fset = {lv.name for lv in failed}
    def has(p):
        return any(n.startswith(p) for n in fset)

    tips = []
    if has("L1"):
        tips.append(f"Ensure it runs: read EVERY quantity you use from `params`, and return "
                    f"exactly {len(mod.STATE_NAMES)} values in the order {mod.STATE_NAMES}.")
    if has("L2"):
        tips.append("Fix the units: each term must have units of (state)/time; a common error "
                    "is forgetting to divide a flow term by the volume.")
    if has("L3") or has("L5"):
        tips.append("Re-derive the balances from first principles - check the inflow/outflow "
                    "terms, the reaction terms, and their signs.")
    if has("L4"):
        tips.append("Respect the physical constraints reported above (conservation, limiting "
                    "cases, non-negativity).")
    if tips:
        lines.append("Guidance:")
        lines += [f"  - {t}" for t in tips]

    lines.append("Return the corrected function in exactly one ```python block - same signature, "
                 "same state order and parameter names, and no prose outside the block.")
    return "\n".join(lines)


def run_loop(provider, model, mod, base_url=None, max_rounds=3, temperature=0.0, max_tokens=3000):
    """Returns a list of {round, score, error_classes, code} - the score trajectory."""
    messages = [{"role": "system", "content": llm.SYSTEM_PROMPT},
                {"role": "user", "content": build_prompt(mod)}]
    trajectory = []
    for rnd in range(1, max_rounds + 1):
        raw = llm.chat(provider, model, messages, temperature=temperature,
                       max_tokens=max_tokens, base_url=base_url)
        code = llm.extract_code(raw)
        res = validate.evaluate(code, mod)
        trajectory.append({"round": rnd, "score": res.score,
                           "error_classes": res.error_classes, "code": code})
        if res.score >= 5:
            break
        messages.append({"role": "assistant", "content": f"```python\n{code}\n```"})
        messages.append({"role": "user", "content": build_feedback(res, mod)})
    return trajectory
