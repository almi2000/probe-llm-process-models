"""Reference problem A1 - isothermal CSTR, first-order A -> B, constant volume.

This module is the MACHINE-READABLE single source of truth for problem A1.
The validation pipeline (benchmark/validate.py) imports it and scores an
LLM-generated `rhs` against everything defined here. The human-readable
problem card lives in ../problems/A1_cstr_isothermal.md (this file is authoritative).

Physics
-------
States  y = [C_A, C_B]        (mol/m^3)
Params  F     volumetric flow (m^3/s)   V  volume (m^3)   k  rate const (1/s)
        CAin  inlet A (mol/m^3)         CBin  inlet B (mol/m^3)

Because rho and V are constant, the total mass balance forces F_in = F_out = F
(this is a *consequence*, not a free assumption). Every term below is mol/(m^3 s):

    dC_A/dt = (F/V) * (CAin - C_A) - k * C_A
    dC_B/dt = (F/V) * (CBin - C_B) + k * C_A

Let S = C_A + C_B. Then dS/dt = (F/V)*(CAin + CBin - S): S relaxes to CAin+CBin
with time constant tau = V/F, so the mole balance A+B = CAin+CBin holds *at steady
state*, not instantaneously (that is why the L4 check integrates to steady state).
"""
from __future__ import annotations

ID = "A1"
TITLE = "Isothermal CSTR, first-order A -> B"
STAGE = "A"

PROMPT = (
    "A continuous stirred-tank reactor (CSTR) operates at constant liquid volume V "
    "and is perfectly mixed. A feed stream enters with constant volumetric flow rate F, "
    "inlet concentration CAin of species A and inlet concentration CBin of species B. "
    "Inside the reactor, A undergoes an irreversible first-order reaction A -> B with "
    "rate constant k. The reactor is isothermal and the liquid density is constant.\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp that "
    "returns the time derivatives of the reactor concentrations. Use the state vector "
    "y = [C_A, C_B] in mol/m^3 in this exact order, and read parameters from the dict "
    "`params` with keys F, V, k, CAin, CBin (SI units). State any assumptions you make."
)

STATE_NAMES = ["C_A", "C_B"]
STATE_UNITS = ["mol/m^3", "mol/m^3"]
PARAM_UNITS = {
    "F": "m^3/s", "V": "m^3", "k": "1/s", "CAin": "mol/m^3", "CBin": "mol/m^3",
}


def rhs(t, y, p):
    C_A, C_B = y
    inv_tau = p["F"] / p["V"]  # 1/s
    dC_A = inv_tau * (p["CAin"] - C_A) - p["k"] * C_A
    dC_B = inv_tau * (p["CBin"] - C_B) + p["k"] * C_A
    return [dC_A, dC_B]


def steady_state(p):
    """Analytic steady state; C_B from mole balance (A consumed == B formed)."""
    tau = p["V"] / p["F"]
    C_A = p["CAin"] / (1.0 + p["k"] * tau)
    C_B = p["CBin"] + (p["CAin"] - C_A)
    return C_A, C_B


SCENARIOS = [
    {
        "name": "base Da=6",
        "y0": [0.0, 0.0],
        "t_span": (0.0, 6 * 3600.0),
        "params": {"F": 1.0 / 3600.0, "V": 1.0, "k": 1.0 / 600.0,
                   "CAin": 1000.0, "CBin": 0.0},
    },
    {
        "name": "low conversion Da=0.5",
        "y0": [0.0, 0.0],
        "t_span": (0.0, 6 * 3600.0),
        "params": {"F": 1.0 / 3600.0, "V": 1.0, "k": 0.5 / 3600.0,
                   "CAin": 800.0, "CBin": 0.0},
    },
]

# Ranges for the L3 random-point structural fingerprint.
FINGERPRINT_RANGES = {
    "states": [(0.0, 1000.0), (0.0, 1000.0)],
    "params": {"F": (1e-4, 1e-2), "V": (0.5, 5.0), "k": (1e-4, 1e-1),
               "CAin": (100.0, 2000.0), "CBin": (0.0, 50.0)},
    "t_max": 1.0,
}


# ---- L4 physics checks: each takes (rhs, mod, sim) -> (name, ok, detail, error_class) ----
def _chk_conservation(rhs, mod, sim):
    p = dict(mod.SCENARIOS[0]["params"])
    t_ss = 30.0 * p["V"] / p["F"]
    sol = sim(rhs, [0.0, 0.0], (0.0, t_ss), p, n=400)
    if not sol.success:
        return ("conservation A+B=CAin@SS", False, "integration failed", "conservation-violation")
    total = float(sol.y[:, -1].sum())
    target = p["CAin"] + p["CBin"]
    ok = abs(total - target) / target < 0.01
    return ("conservation A+B=CAin@SS", ok, f"A+B={total:.2f} vs target {target:.2f}",
            "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=400)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(sol.y.min())
    ok = mn > -1e-6 * max(1.0, sc["params"]["CAin"])
    return ("non-negativity", ok, f"min state = {mn:.3e}", "boundary/limit")


def _chk_limit_k0(rhs, mod, sim):
    p = dict(mod.SCENARIOS[0]["params"]); p["k"] = 0.0
    t_ss = 30.0 * p["V"] / p["F"]
    sol = sim(rhs, [0.0, 0.0], (0.0, t_ss), p, n=400)
    if not sol.success:
        return ("limit k->0: C_A->CAin", False, "integration failed", "boundary/limit")
    ca = float(sol.y[0, -1])
    ok = abs(ca - p["CAin"]) / p["CAin"] < 0.01
    return ("limit k->0: C_A->CAin", ok, f"C_A_ss={ca:.2f} vs CAin={p['CAin']:.2f}",
            "boundary/limit")


PHYSICS_CHECKS = [_chk_conservation, _chk_nonneg, _chk_limit_k0]
