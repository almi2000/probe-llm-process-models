"""Reference problem E1 - isothermal CSTR with a PROCEDURALLY GENERATED reaction network.

This problem is novel by construction: the reaction network was drawn by a random generator
(benchmark/_e1_gen.py, seed 31) subject to two constraints---every reaction is atom-balanced
against random per-species pseudo-atom counts, and every reaction is first or second order---so it
does NOT correspond to any textbook example. It therefore probes whether a model can assemble the
correct species balances for an ARBITRARY given network (a generalization / anti-memorization test),
not whether it can recall a canonical model.

Five species A..E with pseudo-atom counts (masses) [A,B,C,D,E] = [2,3,2,1,2]. The generator produced
the following mass-action network (each reaction conserves the atom count):

    R1:  2 B -> C + 2 E     r1 = k1 * C_B**2      (second order)
    R2:  A   -> E           r2 = k2 * C_A         (first order)
    R3:  B   -> C + D       r3 = k3 * C_B         (first order)
    R4:  B   -> A + D       r4 = k4 * C_B         (first order)

In an isothermal, constant-volume, perfectly-mixed CSTR the species balances are

    dC_A/dt = (F/V)(CAin - C_A)              - r2 + r4
    dC_B/dt = (F/V)(CBin - C_B) - 2 r1 - r3 - r4
    dC_C/dt = (F/V)(CCin - C_C) +   r1 + r3
    dC_D/dt = (F/V)(CDin - C_D) +        r3 + r4
    dC_E/dt = (F/V)(CEin - C_E) + 2 r1        + r2

Because every reaction conserves the atom count, w.C = 2 C_A + 3 C_B + 2 C_C + C_D + 2 C_E is a
reaction invariant, giving an exact steady-state conservation check.
"""
from __future__ import annotations

ID = "E1"
TITLE = "Randomly generated reaction network in a CSTR (novel, anti-leakage)"
STAGE = "E"

# pseudo-atom counts (masses) used for the conservation invariant
MASS = {"A": 2, "B": 3, "C": 2, "D": 1, "E": 2}

PROMPT = (
    "An isothermal, perfectly mixed continuous stirred-tank reactor (CSTR) of constant liquid "
    "volume V is fed with volumetric flow rate F and inlet concentrations CAin, CBin, CCin, CDin, "
    "CEin of five species A, B, C, D, E. The liquid density is constant. The following reaction "
    "network takes place (mass-action kinetics, rate laws as given):\n"
    "    R1:  2 B -> C + 2 E     with r1 = k1 * C_B**2\n"
    "    R2:  A   -> E           with r2 = k2 * C_A\n"
    "    R3:  B   -> C + D       with r3 = k3 * C_B\n"
    "    R4:  B   -> A + D       with r4 = k4 * C_B\n"
    "All reactions are irreversible. Build the species mole balances for the CSTR (accumulation = "
    "inflow - outflow + net generation), taking care of the stoichiometric coefficients (note R1 "
    "consumes two B and produces two E).\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp with the state "
    "vector y = [C_A, C_B, C_C, C_D, C_E] (all mol/m^3) in this exact order. Read parameters from "
    "the dict `params` with keys F, V, k1, k2, k3, k4, CAin, CBin, CCin, CDin, CEin (SI units). "
    "State any assumptions you make."
)

STATE_NAMES = ["C_A", "C_B", "C_C", "C_D", "C_E"]
STATE_UNITS = ["mol/m^3"] * 5
PARAM_UNITS = {
    "F": "m^3/s", "V": "m^3",
    "k1": "m^3/(mol*s)", "k2": "1/s", "k3": "1/s", "k4": "1/s",
    "CAin": "mol/m^3", "CBin": "mol/m^3", "CCin": "mol/m^3",
    "CDin": "mol/m^3", "CEin": "mol/m^3",
}


def rhs(t, y, p):
    C_A, C_B, C_C, C_D, C_E = y
    inv_tau = p["F"] / p["V"]
    r1 = p["k1"] * C_B * C_B     # 2B -> C + 2E
    r2 = p["k2"] * C_A           # A -> E
    r3 = p["k3"] * C_B           # B -> C + D
    r4 = p["k4"] * C_B           # B -> A + D
    dC_A = inv_tau * (p["CAin"] - C_A) - r2 + r4
    dC_B = inv_tau * (p["CBin"] - C_B) - 2.0 * r1 - r3 - r4
    dC_C = inv_tau * (p["CCin"] - C_C) + r1 + r3
    dC_D = inv_tau * (p["CDin"] - C_D) + r3 + r4
    dC_E = inv_tau * (p["CEin"] - C_E) + 2.0 * r1 + r2
    return [dC_A, dC_B, dC_C, dC_D, dC_E]


_BASE = {
    "F": 1.0 / 60.0, "V": 1.0,
    "k1": 0.037, "k2": 0.196, "k3": 0.197, "k4": 0.048,
    "CAin": 0.0, "CBin": 100.0, "CCin": 100.0, "CDin": 0.0, "CEin": 0.0,
}

SCENARIOS = [
    {"name": "base", "y0": [0.0] * 5, "t_span": (0.0, 3000.0), "params": dict(_BASE)},
    {"name": "A-fed, faster R1", "y0": [0.0] * 5, "t_span": (0.0, 3000.0),
     "params": dict(_BASE, CAin=40.0, CBin=120.0, k1=0.08)},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 120.0)] * 5,
    "params": {"F": (5e-3, 5e-2), "V": (0.5, 2.0),
               "k1": (0.01, 0.1), "k2": (0.05, 0.3), "k3": (0.05, 0.3), "k4": (0.01, 0.15),
               "CAin": (0.0, 50.0), "CBin": (50.0, 150.0), "CCin": (0.0, 150.0),
               "CDin": (0.0, 30.0), "CEin": (0.0, 30.0)},
    "t_max": 1.0,
}


def _sim_ss(rhs, mod, sim, params):
    p = params
    return sim(rhs, [0.0] * 5, (0.0, 60.0 * p["V"] / p["F"]), p, n=600)


def _chk_atom_conservation(rhs, mod, sim):
    # w.C = 2CA + 3CB + 2CC + CD + 2CE is a reaction invariant -> equals the feed value at steady state.
    p = dict(mod.SCENARIOS[0]["params"])
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("atom balance w.C @SS", False, "integration failed", "conservation-violation")
    w = [mod.MASS[s] for s in ["A", "B", "C", "D", "E"]]
    total = float(sum(w[i] * sol.y[i, -1] for i in range(5)))
    target = float(sum(w[i] * p[f"C{s}in"] for i, s in enumerate(["A", "B", "C", "D", "E"])))
    ok = abs(total - target) / target < 0.01
    return ("atom balance 2CA+3CB+2CC+CD+2CE @SS", ok, f"{total:.1f} vs {target:.1f}",
            "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=600)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(sol.y.min())
    ok = mn > -1e-6 * 100.0
    return ("non-negativity (all C>=0)", ok, f"min C={mn:.3e}", "boundary/limit")


def _chk_limit_noreaction(rhs, mod, sim):
    # all k=0: pure wash-in, each species -> its feed value.
    p = dict(mod.SCENARIOS[0]["params"])
    for k in ("k1", "k2", "k3", "k4"):
        p[k] = 0.0
    p["CAin"] = 20.0; p["CDin"] = 10.0; p["CEin"] = 5.0
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("limit no reaction -> feed", False, "integration failed", "boundary/limit")
    ends = [float(sol.y[i, -1]) for i in range(5)]
    feed = [p[f"C{s}in"] for s in ["A", "B", "C", "D", "E"]]
    ok = all(abs(e - f) / (f + 1e-9) < 0.01 for e, f in zip(ends, feed))
    return ("limit no reaction: C_i -> C_i,in", ok, f"ends={[round(e,1) for e in ends]}",
            "boundary/limit")


PHYSICS_CHECKS = [_chk_atom_conservation, _chk_nonneg, _chk_limit_noreaction]
