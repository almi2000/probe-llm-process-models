"""Validate-the-validator for the D-tier (harder) problems.

For each problem: the reference must score 5/5 against itself, and a set of hand-written mutants
(each with a specific planted error) must be caught with the expected minimum severity.
"""
from __future__ import annotations
import sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import validate
from run_candidate import PROBLEMS, load_module

d1 = load_module(PROBLEMS["D1"])
d2 = load_module(PROBLEMS["D2"])
d3 = load_module(PROBLEMS["D3"])

results = []
def check(label, code_or_fn, mod, expect_max):
    res = validate.evaluate(code_or_fn, mod)
    ok = res.score <= expect_max
    results.append((label, res.score, expect_max, ok, res.error_classes))
    print(f"[{'OK ' if ok else 'XX '}] {label:34} score {res.score}/5 "
          f"(expect <= {expect_max})  classes={res.error_classes}")

# ---------- references must be perfect ----------
def ref_ok(label, mod):
    res = validate.evaluate(mod.rhs if getattr(mod, 'KIND', 'ode') != 'algebraic' else mod.residuals, mod)
    ok = res.score == 5
    results.append((label, res.score, 5, ok, res.error_classes))
    print(f"[{'OK ' if ok else 'XX '}] {label:34} score {res.score}/5 (expect 5)  {res.error_classes}")

ref_ok("D1 reference", d1)
ref_ok("D2 reference", d2)
ref_ok("D3 reference", d3)

# ---------- D1 mutants ----------
def d1_no_bc(t, y, p):          # wrong inlet BC: node 0 upwind neighbour = 0, not CAin
    y = np.asarray(y, float); n = len(y)//2; CA, CB = y[:n], y[n:]; dz = p["L"]/n
    A_left = np.empty(n); A_left[0]=0.0; A_left[1:]=CA[:-1]
    B_left = np.empty(n); B_left[0]=0.0; B_left[1:]=CB[:-1]
    return np.concatenate([-p["u"]*(CA-A_left)/dz - p["k"]*CA,
                           -p["u"]*(CB-B_left)/dz + p["k"]*CA]).tolist()
def d1_downwind(t, y, p):       # wrong scheme: downwind (forward) difference
    y = np.asarray(y, float); n = len(y)//2; CA, CB = y[:n], y[n:]; dz = p["L"]/n
    A_r = np.empty(n); A_r[-1]=CA[-1]; A_r[:-1]=CA[1:]
    B_r = np.empty(n); B_r[-1]=CB[-1]; B_r[:-1]=CB[1:]
    return np.concatenate([-p["u"]*(A_r-CA)/dz - p["k"]*CA,
                           -p["u"]*(B_r-CB)/dz + p["k"]*CA]).tolist()
def d1_wrong_sign(t, y, p):     # B produced with wrong sign (should be +k*CA)
    y = np.asarray(y, float); n = len(y)//2; CA, CB = y[:n], y[n:]; dz = p["L"]/n
    A_left = np.empty(n); A_left[0]=p["CAin"]; A_left[1:]=CA[:-1]
    B_left = np.empty(n); B_left[0]=p["CBin"]; B_left[1:]=CB[:-1]
    return np.concatenate([-p["u"]*(CA-A_left)/dz - p["k"]*CA,
                           -p["u"]*(CB-B_left)/dz - p["k"]*CA]).tolist()
check("D1 mutant: no inlet BC", d1_no_bc, d1, 3)
check("D1 mutant: downwind scheme", d1_downwind, d1, 2)
check("D1 mutant: wrong B sign", d1_wrong_sign, d1, 2)

# ---------- D2 mutants ----------
def d2_drop_factor2(t, y, p):   # drop the factor 2 on 2A->D consumption of A
    CA,CB,CC,CD=y; it=p["F"]/p["V"]; r1=p["k1"]*CA; r2=p["k2"]*CB; r3=p["k3"]*CA*CA
    return [it*(p["CAin"]-CA)-r1-r3, it*(p["CBin"]-CB)+r1-r2,
            it*(p["CCin"]-CC)+r2, it*(p["CDin"]-CD)+r3]
def d2_B_no_consume(t, y, p):   # forget B -> C consumption in the B balance
    CA,CB,CC,CD=y; it=p["F"]/p["V"]; r1=p["k1"]*CA; r2=p["k2"]*CB; r3=p["k3"]*CA*CA
    return [it*(p["CAin"]-CA)-r1-2*r3, it*(p["CBin"]-CB)+r1,
            it*(p["CCin"]-CC)+r2, it*(p["CDin"]-CD)+r3]
def d2_linear_r3(t, y, p):      # r3 first order instead of second order
    CA,CB,CC,CD=y; it=p["F"]/p["V"]; r1=p["k1"]*CA; r2=p["k2"]*CB; r3=p["k3"]*CA
    return [it*(p["CAin"]-CA)-r1-2*r3, it*(p["CBin"]-CB)+r1-r2,
            it*(p["CCin"]-CC)+r2, it*(p["CDin"]-CD)+r3]
check("D2 mutant: drop factor 2", d2_drop_factor2, d2, 2)
check("D2 mutant: B not consumed", d2_B_no_consume, d2, 2)
check("D2 mutant: r3 linear", d2_linear_r3, d2, 2)

# ---------- D3 mutants ----------
def d3_ideal(u, p):             # ignore NRTL: gamma=1 (constant-K / Raoult)
    psi,xA,yA=u; KA=p["Psat_A"]/p["P"]; KB=p["Psat_B"]/p["P"]
    return [yA-KA*xA, (1-yA)-KB*(1-xA), p["zA"]-(psi*yA+(1-psi)*xA)]
def d3_swap_gamma(u, p):        # apply gamma to the wrong component
    psi,xA,yA=u; gA,gB=d3._gammas(xA,p)
    KA=gB*p["Psat_A"]/p["P"]; KB=gA*p["Psat_B"]/p["P"]
    return [yA-KA*xA, (1-yA)-KB*(1-xA), p["zA"]-(psi*yA+(1-psi)*xA)]
def d3_bad_balance(u, p):       # wrong material balance (use liquid frac where vapour belongs)
    psi,xA,yA=u; gA,gB=d3._gammas(xA,p)
    KA=gA*p["Psat_A"]/p["P"]; KB=gB*p["Psat_B"]/p["P"]
    return [yA-KA*xA, (1-yA)-KB*(1-xA), p["zA"]-((1-psi)*yA+psi*xA)]
check("D3 mutant: ideal (gamma=1)", d3_ideal, d3, 3)
check("D3 mutant: swapped gammas", d3_swap_gamma, d3, 3)
check("D3 mutant: wrong balance", d3_bad_balance, d3, 3)

print("\n=== summary ===")
passed = sum(1 for *_ , ok, _ in results if ok)
print(f"{passed}/{len(results)} checks as expected")
sys.exit(0 if passed == len(results) else 1)
