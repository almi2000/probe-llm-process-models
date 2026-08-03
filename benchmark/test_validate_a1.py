"""Validate the validator: feed deliberately broken 'mutant' models to the A1
pipeline and confirm each level catches the right failure with the right error
class. If the machinery is sound here, we can trust it on real LLM output.

Run:  .venv\\Scripts\\python.exe benchmark\\test_validate_a1.py
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import validate  # noqa: E402


def _load(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


A1 = _load(HERE / "reference" / "a1_cstr_isothermal.py")


# ---- mutants -----------------------------------------------------------------
def m_correct(t, y, p):
    C_A, C_B = y
    inv = p["F"] / p["V"]
    return [inv * (p["CAin"] - C_A) - p["k"] * C_A,
            inv * (p["CBin"] - C_B) + p["k"] * C_A]


def m_sign(t, y, p):                       # reaction sign flipped
    C_A, C_B = y
    inv = p["F"] / p["V"]
    return [inv * (p["CAin"] - C_A) + p["k"] * C_A,
            inv * (p["CBin"] - C_B) - p["k"] * C_A]


def m_missing_B_outflow(t, y, p):          # B never washes out -> accumulates
    C_A, C_B = y
    inv = p["F"] / p["V"]
    return [inv * (p["CAin"] - C_A) - p["k"] * C_A,
            p["k"] * C_A]


def m_units(t, y, p):                      # k*C_A*V -> mol/s, not mol/(m^3 s)
    C_A, C_B = y
    inv = p["F"] / p["V"]
    return [inv * (p["CAin"] - C_A) - p["k"] * C_A * p["V"],
            inv * (p["CBin"] - C_B) + p["k"] * C_A]


def m_coeff(t, y, p):                       # double reaction rate on A only
    C_A, C_B = y
    inv = p["F"] / p["V"]
    return [inv * (p["CAin"] - C_A) - 2.0 * p["k"] * C_A,
            inv * (p["CBin"] - C_B) + p["k"] * C_A]


def m_missing_B(t, y, p):                   # only models A -> wrong shape
    C_A, C_B = y
    inv = p["F"] / p["V"]
    return [inv * (p["CAin"] - C_A) - p["k"] * C_A]


CORRECT_SRC = (
    "def rhs(t, y, params):\n"
    "    C_A, C_B = y\n"
    "    inv = params['F'] / params['V']\n"
    "    return [inv*(params['CAin']-C_A) - params['k']*C_A,\n"
    "            inv*(params['CBin']-C_B) + params['k']*C_A]\n"
)
BROKEN_SRC = "def rhs(t, y, params)\n    return 0\n"   # missing colon


# label, candidate, expected_score, must-contain error class (or None)
CASES = [
    ("correct (callable)",   m_correct,            5, None),
    ("correct (source)",     CORRECT_SRC,          5, None),
    ("sign flip",            m_sign,               2, "structure"),
    ("missing B outflow",    m_missing_B_outflow,  2, "conservation-violation"),
    ("wrong units (k*C*V)",  m_units,              1, "units"),
    ("double rate coeff",    m_coeff,              2, "structure"),
    ("only models A",        m_missing_B,          2, "missing-term"),
    ("broken syntax",        BROKEN_SRC,           0, "syntax"),
]


def main():
    ok = True
    for label, cand, exp_score, exp_class in CASES:
        res = validate.evaluate(cand, A1)
        score_ok = res.score == exp_score
        class_ok = exp_class is None or exp_class in res.error_classes
        status = "OK " if (score_ok and class_ok) else "XX "
        ok = ok and score_ok and class_ok
        print(f"{status} {label:22} -> score {res.score} (want {exp_score})"
              f"  classes={res.error_classes}")
        if not (score_ok and class_ok):
            print(res.report())
    print()
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    print("\n--- detailed report: correct model ---")
    print(validate.evaluate(m_correct, A1).report())
    print("\n--- detailed report: missing B outflow ---")
    print(validate.evaluate(m_missing_B_outflow, A1).report())
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
