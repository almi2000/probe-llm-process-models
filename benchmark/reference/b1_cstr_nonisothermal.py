"""Reference problem B1 - non-isothermal CSTR, exothermic first-order A -> B with cooling.

Machine-readable ground truth. States y = [C_A, C_B, T]. Every mass term is
mol/(m^3 s); every energy term (after dividing by rho*Cp*V) is K/s.

    k(T)   = k0 * exp(-Ea / (R T))                          (1/s)
    r      = k(T) * C_A                                     (mol/(m^3 s))
    dC_A/dt = (F/V)(CAin - C_A) - r
    dC_B/dt = (F/V)(CBin - C_B) + r
    dT/dt   = (F/V)(Tin - T) + (-dHr) r / (rho*Cp)
              - UA (T - Tc) / (rho*Cp*V)

dHr is the reaction enthalpy (negative = exothermic), so (-dHr) is the heat released.
Mild parameters -> single stable steady state (no ignition/multiplicity).
"""
from __future__ import annotations

import numpy as np

ID = "B1"
TITLE = "Non-isothermal CSTR (mass + energy balance, Arrhenius)"
STAGE = "B"

PROMPT = (
    "A continuous stirred-tank reactor (CSTR) of constant liquid volume V is perfectly "
    "mixed and fed with volumetric flow rate F. The feed has concentrations CAin, CBin of "
    "species A and B and temperature Tin. Inside, A undergoes an irreversible first-order "
    "reaction A -> B with Arrhenius rate constant k(T) = k0 * exp(-Ea/(R*T)); the reaction "
    "is exothermic with reaction enthalpy dHr (negative for exothermic). The reactor is "
    "cooled through a jacket characterised by an overall coefficient UA at coolant "
    "temperature Tc. Liquid density rho and heat capacity Cp are constant.\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp with the "
    "state vector y = [C_A, C_B, T] (mol/m^3, mol/m^3, K) in this exact order. Read "
    "parameters from the dict `params` with keys F, V, k0, Ea, R, dHr, rho, Cp, UA, Tin, "
    "Tc, CAin, CBin (SI units). State any assumptions you make."
)

STATE_NAMES = ["C_A", "C_B", "T"]
STATE_UNITS = ["mol/m^3", "mol/m^3", "K"]
PARAM_UNITS = {
    "F": "m^3/s", "V": "m^3", "k0": "1/s", "Ea": "J/mol", "R": "J/(mol*K)",
    "dHr": "J/mol", "rho": "kg/m^3", "Cp": "J/(kg*K)", "UA": "W/K",
    "Tin": "K", "Tc": "K", "CAin": "mol/m^3", "CBin": "mol/m^3",
}


def rhs(t, y, p):
    C_A, C_B, T = y
    inv_tau = p["F"] / p["V"]                       # 1/s
    k = p["k0"] * np.exp(-p["Ea"] / (p["R"] * T))   # 1/s
    r = k * C_A                                      # mol/(m^3 s)
    dC_A = inv_tau * (p["CAin"] - C_A) - r
    dC_B = inv_tau * (p["CBin"] - C_B) + r
    dT = (inv_tau * (p["Tin"] - T)
          + (-p["dHr"]) * r / (p["rho"] * p["Cp"])
          - p["UA"] * (T - p["Tc"]) / (p["rho"] * p["Cp"] * p["V"]))
    return [dC_A, dC_B, dT]


_BASE = {
    "F": 1.0 / 600.0, "V": 1.0, "k0": 1.0e6, "Ea": 6.0e4, "R": 8.314,
    "dHr": -5.0e4, "rho": 1000.0, "Cp": 4180.0, "UA": 100.0,
    "Tin": 350.0, "Tc": 300.0, "CAin": 1000.0, "CBin": 0.0,
}

SCENARIOS = [
    {"name": "base", "y0": [0.0, 0.0, 350.0], "t_span": (0.0, 12000.0), "params": dict(_BASE)},
    {"name": "colder jacket", "y0": [0.0, 0.0, 350.0], "t_span": (0.0, 12000.0),
     "params": dict(_BASE, Tc=290.0, UA=200.0)},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 1000.0), (0.0, 1000.0), (300.0, 400.0)],
    "params": {"F": (5e-4, 5e-3), "V": (0.5, 2.0), "k0": (1e5, 1e7),
               "Ea": (4e4, 8e4), "R": (8.314, 8.314), "dHr": (-8e4, -2e4),
               "rho": (800.0, 1200.0), "Cp": (3000.0, 4500.0), "UA": (50.0, 300.0),
               "Tin": (330.0, 370.0), "Tc": (280.0, 310.0),
               "CAin": (200.0, 1500.0), "CBin": (0.0, 50.0)},
    "t_max": 1.0,
}


def _sim_ss(rhs, mod, sim, params, y0=None):
    p = params
    t_ss = 30.0 * p["V"] / p["F"]
    if y0 is None:
        y0 = [0.0, 0.0, p["Tin"]]
    return sim(rhs, y0, (0.0, t_ss), p, n=600)


def _chk_conservation(rhs, mod, sim):
    p = dict(mod.SCENARIOS[0]["params"])
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("mole balance A+B=CAin@SS", False, "integration failed", "conservation-violation")
    total = float(sol.y[0, -1] + sol.y[1, -1])
    target = p["CAin"] + p["CBin"]
    ok = abs(total - target) / target < 0.01
    return ("mole balance A+B=CAin@SS", ok, f"A+B={total:.2f} vs {target:.2f}",
            "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=600)
    if not sol.success:
        return ("non-negativity (C, T>0)", False, "integration failed", "boundary/limit")
    mn_c = float(min(sol.y[0].min(), sol.y[1].min()))
    mn_T = float(sol.y[2].min())
    ok = mn_c > -1e-6 * sc["params"]["CAin"] and mn_T > 0.0
    return ("non-negativity (C, T>0)", ok, f"min C={mn_c:.3e}, min T={mn_T:.1f}", "boundary/limit")


def _chk_limit_noreaction(rhs, mod, sim):
    # k0=0 and Tc=Tin: no heat source, no reaction -> C_A->CAin, T->Tin.
    p = dict(mod.SCENARIOS[0]["params"]); p["k0"] = 0.0; p["Tc"] = p["Tin"]
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("limit no reaction: C_A->CAin, T->Tin", False, "integration failed", "boundary/limit")
    ca, T = float(sol.y[0, -1]), float(sol.y[2, -1])
    ok = abs(ca - p["CAin"]) / p["CAin"] < 0.01 and abs(T - p["Tin"]) < 0.5
    return ("limit no reaction: C_A->CAin, T->Tin", ok,
            f"C_A={ca:.2f} (CAin={p['CAin']:.0f}), T={T:.2f} (Tin={p['Tin']:.0f})", "boundary/limit")


PHYSICS_CHECKS = [_chk_conservation, _chk_nonneg, _chk_limit_noreaction]
