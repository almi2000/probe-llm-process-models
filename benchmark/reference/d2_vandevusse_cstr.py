"""Reference problem D2 - Van de Vusse CSTR (multiple coupled reactions).

Machine-readable ground truth. Isothermal, constant-volume, perfectly-mixed CSTR with the
Van de Vusse reaction network

    A -> B      (rate r1 = k1 * C_A,   first order)
    B -> C      (rate r2 = k2 * C_B,   first order)
    2A -> D     (rate r3 = k3 * C_A^2, second order in A)

States y = [C_A, C_B, C_C, C_D] (mol/m^3). Every term is mol/(m^3 s):

    dC_A/dt = (F/V)(CAin - C_A) - k1*C_A - 2*k3*C_A^2
    dC_B/dt = (F/V)(CBin - C_B) + k1*C_A - k2*C_B
    dC_C/dt = (F/V)(CCin - C_C) + k2*C_B
    dC_D/dt = (F/V)(CDin - C_D) + k3*C_A^2

Traps: the factor 2 on the 2A -> D consumption of A; B is both produced (from A) and consumed
(to C); D forms from A^2, not from B. The reaction network conserves the A-atom count
C_A + C_B + C_C + 2*C_D (one D holds two A-atoms), which is the steady-state invariant checked.
"""
from __future__ import annotations

ID = "D2"
TITLE = "Van de Vusse CSTR (A->B->C, 2A->D; multiple reactions)"
STAGE = "D"

PROMPT = (
    "An isothermal, perfectly mixed continuous stirred-tank reactor (CSTR) of constant liquid "
    "volume V is fed with volumetric flow rate F and inlet concentrations CAin, CBin, CCin, CDin "
    "of species A, B, C and D. The liquid density is constant. Three irreversible reactions occur "
    "(the Van de Vusse scheme): A -> B with first-order rate r1 = k1*C_A; B -> C with first-order "
    "rate r2 = k2*C_B; and 2A -> D with rate r3 = k3*C_A**2 (second order in A, so two moles of A "
    "are consumed per mole of D formed).\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp with the state "
    "vector y = [C_A, C_B, C_C, C_D] (all mol/m^3) in this exact order. Read parameters from the "
    "dict `params` with keys F, V, k1, k2, k3, CAin, CBin, CCin, CDin (SI units). State any "
    "assumptions you make."
)

STATE_NAMES = ["C_A", "C_B", "C_C", "C_D"]
STATE_UNITS = ["mol/m^3", "mol/m^3", "mol/m^3", "mol/m^3"]
PARAM_UNITS = {
    "F": "m^3/s", "V": "m^3", "k1": "1/s", "k2": "1/s", "k3": "m^3/(mol*s)",
    "CAin": "mol/m^3", "CBin": "mol/m^3", "CCin": "mol/m^3", "CDin": "mol/m^3",
}


def rhs(t, y, p):
    C_A, C_B, C_C, C_D = y
    inv_tau = p["F"] / p["V"]                 # 1/s
    r1 = p["k1"] * C_A                         # A -> B
    r2 = p["k2"] * C_B                         # B -> C
    r3 = p["k3"] * C_A * C_A                   # 2A -> D
    dC_A = inv_tau * (p["CAin"] - C_A) - r1 - 2.0 * r3
    dC_B = inv_tau * (p["CBin"] - C_B) + r1 - r2
    dC_C = inv_tau * (p["CCin"] - C_C) + r2
    dC_D = inv_tau * (p["CDin"] - C_D) + r3
    return [dC_A, dC_B, dC_C, dC_D]


_BASE = {
    "F": 1.0 / 60.0, "V": 1.0, "k1": 0.10, "k2": 0.05, "k3": 1.0e-5,
    "CAin": 100.0, "CBin": 0.0, "CCin": 0.0, "CDin": 0.0,
}

SCENARIOS = [
    {"name": "base", "y0": [0.0, 0.0, 0.0, 0.0], "t_span": (0.0, 1800.0), "params": dict(_BASE)},
    {"name": "faster B->C", "y0": [0.0, 0.0, 0.0, 0.0], "t_span": (0.0, 1800.0),
     "params": dict(_BASE, k2=0.15, CAin=150.0)},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 100.0), (0.0, 100.0), (0.0, 100.0), (0.0, 50.0)],
    "params": {"F": (5e-3, 5e-2), "V": (0.5, 2.0), "k1": (0.02, 0.3),
               "k2": (0.02, 0.3), "k3": (1e-6, 5e-5),
               "CAin": (50.0, 200.0), "CBin": (0.0, 20.0),
               "CCin": (0.0, 20.0), "CDin": (0.0, 20.0)},
    "t_max": 1.0,
}


def _sim_ss(rhs, mod, sim, params, y0=None):
    p = params
    t_ss = 40.0 * p["V"] / p["F"]
    if y0 is None:
        y0 = [0.0, 0.0, 0.0, 0.0]
    return sim(rhs, y0, (0.0, t_ss), p, n=600)


def _chk_atom_conservation(rhs, mod, sim):
    # A-atom balance: C_A + C_B + C_C + 2*C_D is reaction-invariant, so at steady state it
    # equals the feed value CAin + CBin + CCin + 2*CDin.
    p = dict(mod.SCENARIOS[0]["params"])
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("A-atom balance @SS", False, "integration failed", "conservation-violation")
    total = float(sol.y[0, -1] + sol.y[1, -1] + sol.y[2, -1] + 2.0 * sol.y[3, -1])
    target = p["CAin"] + p["CBin"] + p["CCin"] + 2.0 * p["CDin"]
    ok = abs(total - target) / target < 0.01
    return ("A-atom balance CA+CB+CC+2CD @SS", ok, f"{total:.2f} vs {target:.2f}",
            "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=600)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(sol.y.min())
    ok = mn > -1e-6 * sc["params"]["CAin"]
    return ("non-negativity (all C>=0)", ok, f"min C={mn:.3e}", "boundary/limit")


def _chk_limit_noreaction(rhs, mod, sim):
    # k1=k2=k3=0: no reaction, each species washes out to its feed value.
    p = dict(mod.SCENARIOS[0]["params"]); p["k1"] = 0.0; p["k2"] = 0.0; p["k3"] = 0.0
    p["CBin"] = 10.0; p["CCin"] = 5.0; p["CDin"] = 2.0
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("limit no reaction -> feed", False, "integration failed", "boundary/limit")
    ends = [float(sol.y[i, -1]) for i in range(4)]
    feed = [p["CAin"], p["CBin"], p["CCin"], p["CDin"]]
    ok = all(abs(e - f) / (f + 1e-9) < 0.01 for e, f in zip(ends, feed))
    return ("limit no reaction: C_i -> C_i,in", ok, f"ends={[round(e,2) for e in ends]} vs {feed}",
            "boundary/limit")


PHYSICS_CHECKS = [_chk_atom_conservation, _chk_nonneg, _chk_limit_noreaction]
