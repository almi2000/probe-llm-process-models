"""Reference problem C2 - flowsheet: two CSTRs in series with recycle.

Machine-readable ground truth (ODE). Fresh feed F0 (CA0, CB0) is mixed with a recycle
stream (flow R, taken from reactor-2 outlet) and fed to reactor 1; reactor-1 outlet feeds
reactor 2; part of reactor-2 outlet (R) is recycled, the rest (F0) is product.

State y = [CA1, CB1, CA2, CB2] (mol/m^3). First-order A -> B in both reactors (rate k*CA_i).
Constant volumes V1, V2 => every reactor throughput is F0 + R.

    dCA1/dt = (F0*CA0 + R*CA2 - (F0+R)*CA1)/V1 - k*CA1
    dCB1/dt = (F0*CB0 + R*CB2 - (F0+R)*CB1)/V1 + k*CA1
    dCA2/dt = (F0+R)*(CA1 - CA2)/V2 - k*CA2
    dCB2/dt = (F0+R)*(CB1 - CB2)/V2 + k*CA2

Steady-state invariants: CA_i + CB_i = CA0 + CB0 (moles conserved, A->B 1:1).
"""
from __future__ import annotations

ID = "C2"
TITLE = "Two CSTRs in series with recycle (flowsheet)"
STAGE = "C"

PROMPT = (
    "Consider a small flowsheet of two perfectly mixed, isothermal continuous stirred-tank "
    "reactors (CSTRs) in series, each of constant liquid volume (V1 and V2). A fresh feed of "
    "volumetric flow rate F0 and inlet concentrations CA0, CB0 of species A and B is mixed "
    "with a recycle stream and enters reactor 1. Reactor 1's outlet flows to reactor 2. A "
    "recycle stream of volumetric flow rate R is drawn from reactor 2's outlet and returned "
    "to the mixing point ahead of reactor 1; the remainder of reactor 2's outlet is product. "
    "In both reactors A undergoes an irreversible first-order reaction A -> B with rate "
    "constant k. The liquid density is constant.\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp with the "
    "state vector y = [CA1, CB1, CA2, CB2] (all mol/m^3, reactor 1 then reactor 2) in this "
    "exact order. Read parameters from the dict `params` with keys F0, R, V1, V2, k, CA0, "
    "CB0 (SI units). State any assumptions you make."
)

STATE_NAMES = ["CA1", "CB1", "CA2", "CB2"]
STATE_UNITS = ["mol/m^3", "mol/m^3", "mol/m^3", "mol/m^3"]
PARAM_UNITS = {
    "F0": "m^3/s", "R": "m^3/s", "V1": "m^3", "V2": "m^3", "k": "1/s",
    "CA0": "mol/m^3", "CB0": "mol/m^3",
}


def rhs(t, y, p):
    CA1, CB1, CA2, CB2 = y
    F0, R, V1, V2, k = p["F0"], p["R"], p["V1"], p["V2"], p["k"]
    thr = F0 + R                         # throughput through both reactors
    dCA1 = (F0 * p["CA0"] + R * CA2 - thr * CA1) / V1 - k * CA1
    dCB1 = (F0 * p["CB0"] + R * CB2 - thr * CB1) / V1 + k * CA1
    dCA2 = thr * (CA1 - CA2) / V2 - k * CA2
    dCB2 = thr * (CB1 - CB2) / V2 + k * CA2
    return [dCA1, dCB1, dCA2, dCB2]


_BASE = {"F0": 1.0 / 3600.0, "R": 0.5 / 3600.0, "V1": 1.0, "V2": 1.0,
         "k": 1.0 / 1200.0, "CA0": 1000.0, "CB0": 0.0}

SCENARIOS = [
    {"name": "base", "y0": [0.0, 0.0, 0.0, 0.0], "t_span": (0.0, 60000.0), "params": dict(_BASE)},
    {"name": "high recycle", "y0": [0.0, 0.0, 0.0, 0.0], "t_span": (0.0, 60000.0),
     "params": dict(_BASE, R=2.0 / 3600.0)},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 1000.0)] * 4,
    "params": {"F0": (1e-4, 5e-3), "R": (0.0, 5e-3), "V1": (0.5, 3.0), "V2": (0.5, 3.0),
               "k": (1e-4, 5e-3), "CA0": (100.0, 2000.0), "CB0": (0.0, 50.0)},
    "t_max": 1.0,
}


def _sim_ss(rhs, mod, sim, params):
    t_ss = 40.0 * max(params["V1"], params["V2"]) / params["F0"]
    return sim(rhs, [0.0, 0.0, 0.0, 0.0], (0.0, t_ss), params, n=800)


def _chk_conservation(rhs, mod, sim):
    p = dict(mod.SCENARIOS[0]["params"])
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("CA_i+CB_i=CA0+CB0 @SS (both reactors)", False, "integration failed",
                "conservation-violation")
    tot1 = float(sol.y[0, -1] + sol.y[1, -1])
    tot2 = float(sol.y[2, -1] + sol.y[3, -1])
    target = p["CA0"] + p["CB0"]
    ok = abs(tot1 - target) / target < 0.01 and abs(tot2 - target) / target < 0.01
    return ("CA_i+CB_i=CA0+CB0 @SS (both reactors)", ok,
            f"tank1={tot1:.1f}, tank2={tot2:.1f} vs {target:.1f}", "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=800)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(sol.y.min())
    ok = mn > -1e-6 * sc["params"]["CA0"]
    return ("non-negativity", ok, f"min state = {mn:.3e}", "boundary/limit")


def _chk_limit_k0(rhs, mod, sim):
    # No reaction: both reactors approach the fresh-feed composition (CA0, CB0).
    p = dict(mod.SCENARIOS[0]["params"]); p["k"] = 0.0
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("limit k->0: all -> feed", False, "integration failed", "boundary/limit")
    ca1, ca2 = float(sol.y[0, -1]), float(sol.y[2, -1])
    ok = abs(ca1 - p["CA0"]) / p["CA0"] < 0.01 and abs(ca2 - p["CA0"]) / p["CA0"] < 0.01
    return ("limit k->0: all -> feed", ok, f"CA1={ca1:.1f}, CA2={ca2:.1f} vs {p['CA0']:.0f}",
            "boundary/limit")


PHYSICS_CHECKS = [_chk_conservation, _chk_nonneg, _chk_limit_k0]
