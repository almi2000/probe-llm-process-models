"""Validate the validator on problems B1, B2, B3.

For each problem we check two things:
  (1) the reference rhs scores 5/5 against itself  -> reference is self-consistent,
      simulable, and its own physics checks pass (catches bugs in the reference);
  (2) targeted mutants are caught with the right error class.

Run:  .venv\\Scripts\\python.exe benchmark\\test_validate_bcd.py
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


B1 = _load("b1_cstr_nonisothermal.py")
B2 = _load("b2_semibatch_varvolume.py")
B3 = _load("b3_cstr_secondorder.py")

import numpy as np  # noqa: E402


# ---- B1 mutants --------------------------------------------------------------
def b1_heat_sign(t, y, p):                      # forgets exothermic sign (uses +dHr)
    C_A, C_B, T = y
    inv = p["F"] / p["V"]
    k = p["k0"] * np.exp(-p["Ea"] / (p["R"] * T))
    r = k * C_A
    return [inv * (p["CAin"] - C_A) - r, inv * (p["CBin"] - C_B) + r,
            inv * (p["Tin"] - T) + (p["dHr"]) * r / (p["rho"] * p["Cp"])
            - p["UA"] * (T - p["Tc"]) / (p["rho"] * p["Cp"] * p["V"])]


def b1_no_cooling(t, y, p):                      # drops the jacket term entirely
    C_A, C_B, T = y
    inv = p["F"] / p["V"]
    k = p["k0"] * np.exp(-p["Ea"] / (p["R"] * T))
    r = k * C_A
    return [inv * (p["CAin"] - C_A) - r, inv * (p["CBin"] - C_B) + r,
            inv * (p["Tin"] - T) + (-p["dHr"]) * r / (p["rho"] * p["Cp"])]


# ---- B2 mutants --------------------------------------------------------------
def b2_no_dilution(t, y, p):                     # forgets the dilution term on C
    C_A, C_B, V = y
    return [p["Fin"] * p["CAin"] / V - p["k"] * C_A,
            p["Fin"] * p["CBin"] / V + p["k"] * C_A,
            p["Fin"]]


def b2_const_volume(t, y, p):                    # treats V as constant (dV/dt = 0)
    C_A, C_B, V = y
    inv = p["Fin"] / V
    return [inv * (p["CAin"] - C_A) - p["k"] * C_A,
            inv * (p["CBin"] - C_B) + p["k"] * C_A,
            0.0]


# ---- B3 mutants --------------------------------------------------------------
def b3_first_order(t, y, p):                     # writes first order -> unit mismatch
    C_A, C_B = y
    inv = p["F"] / p["V"]
    r = p["k"] * C_A
    return [inv * (p["CAin"] - C_A) - 2.0 * r, inv * (p["CBin"] - C_B) + r]


def b3_no_stoich(t, y, p):                       # drops stoichiometric factor 2 on A
    C_A, C_B = y
    inv = p["F"] / p["V"]
    r = p["k"] * C_A ** 2
    return [inv * (p["CAin"] - C_A) - r, inv * (p["CBin"] - C_B) + r]


CASES = [
    ("B1 reference",        B1, B1.rhs,        5, None),
    ("B1 heat sign flip",   B1, b1_heat_sign,  2, "structure"),
    ("B1 no cooling term",  B1, b1_no_cooling, 2, "structure"),
    ("B2 reference",        B2, B2.rhs,        5, None),
    ("B2 no dilution",      B2, b2_no_dilution, 2, "conservation-violation"),
    ("B2 constant volume",  B2, b2_const_volume, 2, "structure"),
    ("B3 reference",        B3, B3.rhs,        5, None),
    ("B3 first order",      B3, b3_first_order, 1, "units"),
    ("B3 no stoich 2",      B3, b3_no_stoich,  2, "conservation-violation"),
]


def main():
    ok = True
    for label, mod, cand, exp_score, exp_class in CASES:
        res = validate.evaluate(cand, mod)
        score_ok = res.score == exp_score
        class_ok = exp_class is None or exp_class in res.error_classes
        good = score_ok and class_ok
        ok = ok and good
        print(f"{'OK ' if good else 'XX '} {label:22} -> score {res.score} "
              f"(want {exp_score})  classes={res.error_classes}")
        if not good:
            print(res.report())
    print("\n" + ("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
