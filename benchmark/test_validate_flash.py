"""Validate the validator on the algebraic flash problem C1.

  (1) the reference residuals score 5/5 against itself;
  (2) targeted mutants (wrong balance basis, swapped K, wrong shape, syntax) are caught.

Run:  .venv\\Scripts\\python.exe benchmark\\test_validate_flash.py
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


C1 = _load("c1_flash_binary.py")


def m_bad_balance(u, p):                 # drops (1-psi) weighting on the liquid term
    psi, xA, yA = u
    return [yA - p["K_A"] * xA, (1 - yA) - p["K_B"] * (1 - xA),
            p["zA"] - (psi * yA + xA)]


def m_swapped_K(u, p):                   # swaps K_A and K_B in equilibrium
    psi, xA, yA = u
    return [yA - p["K_B"] * xA, (1 - yA) - p["K_A"] * (1 - xA),
            p["zA"] - (psi * yA + (1 - psi) * xA)]


def m_wrong_shape(u, p):                 # returns only 2 residuals
    psi, xA, yA = u
    return [yA - p["K_A"] * xA, p["zA"] - (psi * yA + (1 - psi) * xA)]


BROKEN_SRC = "def residuals(u, params)\n    return [0, 0, 0]\n"   # missing colon

CASES = [
    ("reference",          C1.residuals,  5, None),
    ("bad balance basis",  m_bad_balance, 2, "structure"),
    ("swapped K_A/K_B",    m_swapped_K,   2, "structure"),
    ("wrong shape (2)",    m_wrong_shape, 2, "missing-term"),
    ("broken syntax",      BROKEN_SRC,    0, "syntax"),
]


def main():
    ok = True
    for label, cand, exp_score, exp_class in CASES:
        res = validate.evaluate(cand, C1)
        score_ok = res.score == exp_score
        class_ok = exp_class is None or exp_class in res.error_classes
        good = score_ok and class_ok
        ok = ok and good
        print(f"{'OK ' if good else 'XX '} {label:20} -> score {res.score} "
              f"(want {exp_score})  classes={res.error_classes}")
        if not good:
            print(res.report())
    print("\n" + ("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"))
    print("\n--- detailed report: reference ---")
    print(validate.evaluate(C1.residuals, C1).report())
    print("\n--- detailed report: bad balance basis ---")
    print(validate.evaluate(m_bad_balance, C1).report())
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
