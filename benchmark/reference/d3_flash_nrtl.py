"""Reference problem D3 - non-ideal isothermal binary flash with NRTL activity coefficients.

ALGEBRAIC problem (KIND='algebraic'). Unlike the constant-K flash (C1), the vapour-liquid
equilibrium here is non-ideal: the K-values depend on the liquid composition through the NRTL
activity-coefficient model (modified Raoult's law),

    K_i(x) = gamma_i(x) * Psat_i / P .

For a binary mixture (A, B) with x_B = 1 - x_A, the NRTL activity coefficients are

    G_AB = exp(-alpha * tau_AB),   G_BA = exp(-alpha * tau_BA)
    ln gamma_A = x_B^2 [ tau_BA (G_BA/(x_A + x_B G_BA))^2 + tau_AB G_AB/(x_B + x_A G_AB)^2 ]
    ln gamma_B = x_A^2 [ tau_AB (G_AB/(x_B + x_A G_AB))^2 + tau_BA G_BA/(x_A + x_B G_BA)^2 ] .

Unknowns u = [psi, x_A, y_A] (vapour fraction psi=V/F on a 1-mol feed basis, liquid and vapour
mole fractions of A). MESH residuals:

    equilibrium A:       y_A       = K_A(x) * x_A
    equilibrium B:       1 - y_A   = K_B(x) * (1 - x_A)
    component balance A: z_A       = psi*y_A + (1-psi)*x_A

The K-values now couple to x_A through gamma, so the system is nonlinear and must be root-found.
"""
from __future__ import annotations

import math

ID = "D3"
TITLE = "Non-ideal binary flash (NRTL activity coefficients, algebraic)"
STAGE = "D"
KIND = "algebraic"

PROMPT = (
    "An isothermal, isobaric flash drum separates a binary feed (components A and B) into vapour "
    "and liquid streams in equilibrium. On a 1-mol feed basis the feed mole fraction of A is zA. "
    "The vapour-liquid equilibrium is NON-IDEAL: by modified Raoult's law the K-value of each "
    "component is K_i = gamma_i * Psat_i / P, where Psat_i is the pure-component saturation "
    "pressure, P the drum pressure, and gamma_i the liquid-phase activity coefficient from the "
    "binary NRTL model. With x_B = 1 - x_A, alpha the non-randomness parameter and tau_AB, tau_BA "
    "the binary interaction parameters, define G_AB = exp(-alpha*tau_AB), G_BA = exp(-alpha*tau_BA) "
    "and\n"
    "  ln(gamma_A) = x_B**2 * ( tau_BA*(G_BA/(x_A + x_B*G_BA))**2 + tau_AB*G_AB/(x_B + x_A*G_AB)**2 )\n"
    "  ln(gamma_B) = x_A**2 * ( tau_AB*(G_AB/(x_B + x_A*G_AB))**2 + tau_BA*G_BA/(x_A + x_B*G_BA)**2 ).\n\n"
    "Provide a Python function `residuals(u, params)` returning a list of THREE residuals (each "
    "zero at the solution) for u = [psi, x_A, y_A], where psi = V/F is the vapour fraction. Read "
    "zA, Psat_A, Psat_B, P, tau_AB, tau_BA, alpha from the dict `params`. Encode the two "
    "equilibrium relations (using K_i = gamma_i*Psat_i/P) and the component-A material balance "
    "(use xB = 1 - x_A and yB = 1 - y_A). State any assumptions you make."
)

UNKNOWN_NAMES = ["psi", "x_A", "y_A"]
PARAM_UNITS = {
    "zA": "dimensionless", "Psat_A": "kPa", "Psat_B": "kPa", "P": "kPa",
    "tau_AB": "dimensionless", "tau_BA": "dimensionless", "alpha": "dimensionless",
}


def _gammas(xA, p):
    xB = 1.0 - xA
    G_AB = math.exp(-p["alpha"] * p["tau_AB"])
    G_BA = math.exp(-p["alpha"] * p["tau_BA"])
    ln_gA = xB * xB * (p["tau_BA"] * (G_BA / (xA + xB * G_BA)) ** 2
                       + p["tau_AB"] * G_AB / (xB + xA * G_AB) ** 2)
    ln_gB = xA * xA * (p["tau_AB"] * (G_AB / (xB + xA * G_AB)) ** 2
                       + p["tau_BA"] * G_BA / (xA + xB * G_BA) ** 2)
    return math.exp(ln_gA), math.exp(ln_gB)


def residuals(u, p):
    psi, xA, yA = u
    gA, gB = _gammas(xA, p)
    K_A = gA * p["Psat_A"] / p["P"]
    K_B = gB * p["Psat_B"] / p["P"]
    return [
        yA - K_A * xA,                       # equilibrium A
        (1.0 - yA) - K_B * (1.0 - xA),       # equilibrium B
        p["zA"] - (psi * yA + (1.0 - psi) * xA),  # component balance A
    ]


def guess(p):
    # Warm start near the physical two-phase root: freeze the activity coefficients at x=zA,
    # form ideal K-values, and solve the two-component Rachford-Rice equation for psi. This steers
    # the root-finder away from the trivial (x=y=z) and out-of-range roots. Shared by the reference
    # and every candidate (candidates supply only residuals), so it does not advantage either.
    gA, gB = _gammas(p["zA"], p)
    KA = gA * p["Psat_A"] / p["P"]
    KB = gB * p["Psat_B"] / p["P"]
    z = [p["zA"], 1.0 - p["zA"]]
    K = [KA, KB]

    def rr(psi):
        return sum(zi * (Ki - 1.0) / (1.0 + psi * (Ki - 1.0)) for zi, Ki in zip(z, K))

    lo, hi = 1e-6, 1.0 - 1e-6
    if rr(lo) * rr(hi) < 0.0:
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if rr(lo) * rr(mid) <= 0.0:
                hi = mid
            else:
                lo = mid
        psi = 0.5 * (lo + hi)
    else:
        psi = 0.5
    xA = p["zA"] / (1.0 + psi * (KA - 1.0))
    xA = min(max(xA, 1e-6), 1.0 - 1e-6)
    yA = min(max(KA * xA, 1e-6), 1.0 - 1e-6)
    return [psi, xA, yA]


def solution(p):
    from scipy.optimize import fsolve
    sol, _info, ier, _msg = fsolve(lambda u: residuals(list(u), dict(p)), guess(p),
                                   full_output=True)
    return [float(sol[0]), float(sol[1]), float(sol[2])]


SCENARIOS = [
    {"name": "base", "params": {"zA": 0.50, "Psat_A": 180.0, "Psat_B": 45.0, "P": 110.0,
                                "tau_AB": 0.50, "tau_BA": 0.30, "alpha": 0.30}},
    {"name": "leaner feed", "params": {"zA": 0.40, "Psat_A": 180.0, "Psat_B": 45.0, "P": 100.0,
                                       "tau_AB": 0.60, "tau_BA": 0.35, "alpha": 0.30}},
]


# ---- algebraic physics checks: (solution, params, mod) -> (name, ok, detail, class) ----
def _chk_bounds(u, p, mod):
    psi, xA, yA = u
    ok = (-1e-9 <= psi <= 1 + 1e-9) and (0 <= xA <= 1) and (0 <= yA <= 1)
    return ("bounds 0<=psi,x,y<=1", ok, f"psi={psi:.3f}, xA={xA:.3f}, yA={yA:.3f}", "boundary/limit")


def _chk_component_balance(u, p, mod):
    psi, xA, yA = u
    lhs = psi * yA + (1.0 - psi) * xA
    ok = abs(lhs - p["zA"]) < 1e-4
    return ("component balance zA=psi*yA+(1-psi)*xA", ok, f"{lhs:.4f} vs zA={p['zA']:.4f}",
            "conservation-violation")


def _chk_equilibrium(u, p, mod):
    psi, xA, yA = u
    gA, gB = _gammas(xA, p)
    K_A = gA * p["Psat_A"] / p["P"]
    K_B = gB * p["Psat_B"] / p["P"]
    ok = abs(yA - K_A * xA) < 1e-4 and abs((1 - yA) - K_B * (1 - xA)) < 1e-4
    return ("NRTL equilibrium y=K(x)*x (both)", ok, f"yA={yA:.4f} vs K_A*xA={K_A * xA:.4f}",
            "structure")


PHYSICS_CHECKS = [_chk_bounds, _chk_component_balance, _chk_equilibrium]
