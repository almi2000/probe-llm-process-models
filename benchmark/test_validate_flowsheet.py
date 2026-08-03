"""Validate the validator on the recycle flowsheet C2: reference scores 5/5, and
recycle-specific mutants (missing recycle at the mixing node, wrong throughput through
reactor 2) are caught.

Run:  .venv\\Scripts\\python.exe benchmark\\test_validate_flowsheet.py
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import validate  # noqa: E402


def _load(name):
    path = HERE / "reference" / name
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


C2 = _load("c2_two_cstr_recycle.py")


def m_no_recycle_mix(t, y, p):        # reactor 1 ignores the recycle stream at the mix node
    CA1, CB1, CA2, CB2 = y
    F0, R, V1, V2, k = p["F0"], p["R"], p["V1"], p["V2"], p["k"]
    thr = F0 + R
    return [F0 * (p["CA0"] - CA1) / V1 - k * CA1,
            F0 * (p["CB0"] - CB1) / V1 + k * CA1,
            thr * (CA1 - CA2) / V2 - k * CA2,
            thr * (CB1 - CB2) / V2 + k * CA2]


def m_wrong_throughput(t, y, p):      # reactor 2 uses F0 instead of F0+R
    CA1, CB1, CA2, CB2 = y
    F0, R, V1, V2, k = p["F0"], p["R"], p["V1"], p["V2"], p["k"]
    thr = F0 + R
    return [(F0 * p["CA0"] + R * CA2 - thr * CA1) / V1 - k * CA1,
            (F0 * p["CB0"] + R * CB2 - thr * CB1) / V1 + k * CA1,
            F0 * (CA1 - CA2) / V2 - k * CA2,
            F0 * (CB1 - CB2) / V2 + k * CB2]


CASES = [
    ("reference",           C2.rhs,            5, None),
    ("no recycle at mixer", m_no_recycle_mix,  2, "structure"),
    ("wrong throughput R2", m_wrong_throughput, 2, "structure"),
]


def main():
    ok = True
    for label, cand, exp_score, exp_class in CASES:
        res = validate.evaluate(cand, C2)
        good = res.score == exp_score and (exp_class is None or exp_class in res.error_classes)
        ok = ok and good
        print(f"{'OK ' if good else 'XX '} {label:20} -> score {res.score} "
              f"(want {exp_score})  classes={res.error_classes}")
        if not good:
            print(res.report())
    print("\n" + ("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
