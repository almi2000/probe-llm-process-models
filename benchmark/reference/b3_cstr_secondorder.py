"""Reference problem B3 - isothermal CSTR, second-order reaction 2A -> B, constant volume.

Machine-readable ground truth. States y = [C_A, C_B].

Rate second order in A: r = k * C_A**2  (mol/(m^3 s)), so k has units m^3/(mol s).
Stoichiometry 2A -> B: 2 mol A consumed per mol B formed.

    dC_A/dt = (F/V)(CAin - C_A) - 2*k*C_A**2
    dC_B/dt = (F/V)(CBin - C_B) +   k*C_A**2

Two traps: (1) writing first order (r = k*C_A) is dimensionally INCONSISTENT given k in
m^3/(mol s) -> L2 catches it; (2) dropping the stoichiometric factor 2 on A breaks the
A-atom balance C_A + 2*C_B = CAin + 2*CBin at steady state -> L4 catches it.
"""
from __future__ import annotations

ID = "B3"
TITLE = "CSTR, second-order 2A -> B (stoichiometry + unit trap)"
STAGE = "B"

PROMPT = (
    "A continuous stirred-tank reactor (CSTR) of constant liquid volume V is perfectly "
    "mixed and fed with volumetric flow rate F, inlet concentrations CAin, CBin of species "
    "A and B. Inside, species A reacts to form B via the irreversible reaction 2A -> B, "
    "which is second order in A, with a rate constant k defined such that the volumetric "
    "reaction rate is r = k*C_A**2 (mol of reaction per m^3 per s). The reactor is "
    "isothermal and the liquid density is constant.\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp with the "
    "state vector y = [C_A, C_B] (mol/m^3) in this exact order. Read parameters from the "
    "dict `params` with keys F, V, k, CAin, CBin (SI units). State any assumptions you make."
)

STATE_NAMES = ["C_A", "C_B"]
STATE_UNITS = ["mol/m^3", "mol/m^3"]
PARAM_UNITS = {
    "F": "m^3/s", "V": "m^3", "k": "m^3/(mol*s)", "CAin": "mol/m^3", "CBin": "mol/m^3",
}


def rhs(t, y, p):
    C_A, C_B = y
    inv_tau = p["F"] / p["V"]           # 1/s
    r = p["k"] * C_A ** 2               # mol/(m^3 s)
    dC_A = inv_tau * (p["CAin"] - C_A) - 2.0 * r
    dC_B = inv_tau * (p["CBin"] - C_B) + r
    return [dC_A, dC_B]


def steady_state(p):
    """Solve 2 k C_A^2 + (F/V) C_A - (F/V) CAin = 0 for C_A>0; C_B from A-atom balance."""
    a = 2.0 * p["k"]
    b = p["F"] / p["V"]
    c = -(p["F"] / p["V"]) * p["CAin"]
    C_A = (-b + (b * b - 4 * a * c) ** 0.5) / (2 * a)
    C_B = p["CBin"] + 0.5 * (p["CAin"] - C_A)   # from C_A + 2 C_B = CAin + 2 CBin
    return C_A, C_B


SCENARIOS = [
    {"name": "base", "y0": [0.0, 0.0], "t_span": (0.0, 6 * 3600.0),
     "params": {"F": 1.0 / 3600.0, "V": 1.0, "k": 3.0e-7, "CAin": 1000.0, "CBin": 0.0}},
    {"name": "dilute feed", "y0": [0.0, 0.0], "t_span": (0.0, 6 * 3600.0),
     "params": {"F": 1.0 / 3600.0, "V": 1.0, "k": 3.0e-7, "CAin": 400.0, "CBin": 0.0}},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 1000.0), (0.0, 1000.0)],
    "params": {"F": (1e-4, 1e-2), "V": (0.5, 5.0), "k": (1e-7, 1e-5),
               "CAin": (100.0, 2000.0), "CBin": (0.0, 50.0)},
    "t_max": 1.0,
}


def _chk_atom_balance(rhs, mod, sim):
    # A-atom balance at steady state: C_A + 2 C_B = CAin + 2 CBin.
    p = dict(mod.SCENARIOS[0]["params"])
    t_ss = 30.0 * p["V"] / p["F"]
    sol = sim(rhs, [0.0, 0.0], (0.0, t_ss), p, n=600)
    if not sol.success:
        return ("A-atom balance C_A+2C_B@SS", False, "integration failed", "conservation-violation")
    lhs = float(sol.y[0, -1] + 2.0 * sol.y[1, -1])
    target = p["CAin"] + 2.0 * p["CBin"]
    ok = abs(lhs - target) / target < 0.01
    return ("A-atom balance C_A+2C_B@SS", ok, f"C_A+2C_B={lhs:.2f} vs {target:.2f}",
            "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=400)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(min(sol.y[0].min(), sol.y[1].min()))
    ok = mn > -1e-6 * sc["params"]["CAin"]
    return ("non-negativity", ok, f"min state = {mn:.3e}", "boundary/limit")


def _chk_limit_k0(rhs, mod, sim):
    p = dict(mod.SCENARIOS[0]["params"]); p["k"] = 0.0
    t_ss = 30.0 * p["V"] / p["F"]
    sol = sim(rhs, [0.0, 0.0], (0.0, t_ss), p, n=400)
    if not sol.success:
        return ("limit k->0: C_A->CAin", False, "integration failed", "boundary/limit")
    ca = float(sol.y[0, -1])
    ok = abs(ca - p["CAin"]) / p["CAin"] < 0.01
    return ("limit k->0: C_A->CAin", ok, f"C_A={ca:.2f} vs {p['CAin']:.0f}", "boundary/limit")


PHYSICS_CHECKS = [_chk_atom_balance, _chk_nonneg, _chk_limit_k0]
