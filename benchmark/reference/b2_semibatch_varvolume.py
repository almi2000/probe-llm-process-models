"""Reference problem B2 - isothermal semi-batch reactor, first-order A -> B, variable volume.

Machine-readable ground truth. States y = [C_A, C_B, V]. Feed flows in at Fin, there is
NO outflow, so the liquid volume grows: dV/dt = Fin.

The trap: writing concentration balances requires the dilution term. From the mole
(holdup) balance d(V*C)/dt and dV/dt = Fin:

    dV/dt   = Fin
    dC_A/dt = (Fin/V)(CAin - C_A) - k*C_A       # the (Fin/V)*C_A part is the dilution
    dC_B/dt = (Fin/V)(CBin - C_B) + k*C_A

A model that forgets the dilution term (e.g. dC_A/dt = Fin*CAin/V - k*C_A) violates the
mole balance n_A + n_B = V*(C_A+C_B) = (fed moles) + (initial moles).
"""
from __future__ import annotations

ID = "B2"
TITLE = "Semi-batch reactor, variable volume (dilution trap)"
STAGE = "B"

PROMPT = (
    "A semi-batch stirred reactor is perfectly mixed and isothermal. It initially holds a "
    "liquid volume V of a mixture. A feed enters with constant volumetric flow rate Fin and "
    "inlet concentrations CAin, CBin of species A and B; there is NO outflow, so the liquid "
    "volume increases over time. Inside, A undergoes an irreversible first-order reaction "
    "A -> B with rate constant k. The liquid density is constant.\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp with the "
    "state vector y = [C_A, C_B, V] (mol/m^3, mol/m^3, m^3) in this exact order, giving the "
    "time derivatives of the two concentrations and the volume. Read parameters from the "
    "dict `params` with keys Fin, k, CAin, CBin (SI units). State any assumptions you make."
)

STATE_NAMES = ["C_A", "C_B", "V"]
STATE_UNITS = ["mol/m^3", "mol/m^3", "m^3"]
PARAM_UNITS = {"Fin": "m^3/s", "k": "1/s", "CAin": "mol/m^3", "CBin": "mol/m^3"}


def rhs(t, y, p):
    C_A, C_B, V = y
    inv_tau = p["Fin"] / V                          # 1/s (time-varying via V)
    dC_A = inv_tau * (p["CAin"] - C_A) - p["k"] * C_A
    dC_B = inv_tau * (p["CBin"] - C_B) + p["k"] * C_A
    dV = p["Fin"]
    return [dC_A, dC_B, dV]


SCENARIOS = [
    {"name": "base", "y0": [0.0, 0.0, 0.5], "t_span": (0.0, 300.0),
     "params": {"Fin": 1.0e-3, "k": 1.0e-3, "CAin": 1000.0, "CBin": 0.0}},
    {"name": "faster reaction", "y0": [50.0, 0.0, 0.5], "t_span": (0.0, 300.0),
     "params": {"Fin": 1.0e-3, "k": 5.0e-3, "CAin": 1000.0, "CBin": 0.0}},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 1000.0), (0.0, 1000.0), (0.1, 2.0)],
    "params": {"Fin": (1e-4, 1e-2), "k": (1e-4, 1e-1), "CAin": (100.0, 2000.0),
               "CBin": (0.0, 50.0)},
    "t_max": 1.0,
}


def _chk_mole_balance(rhs, mod, sim):
    # n_A + n_B = V*(C_A+C_B) must equal initial moles + fed moles at all times.
    sc = mod.SCENARIOS[0]; p = sc["params"]; y0 = sc["y0"]; tf = sc["t_span"][1]
    sol = sim(rhs, y0, sc["t_span"], p, n=400)
    if not sol.success:
        return ("mole balance n_A+n_B = fed+initial", False, "integration failed",
                "conservation-violation")
    V_end = float(sol.y[2, -1])
    moles_end = V_end * float(sol.y[0, -1] + sol.y[1, -1])
    moles0 = y0[2] * (y0[0] + y0[1])
    fed = p["Fin"] * (p["CAin"] + p["CBin"]) * tf
    target = moles0 + fed
    ok = abs(moles_end - target) / target < 0.01
    return ("mole balance n_A+n_B = fed+initial", ok,
            f"moles={moles_end:.2f} vs {target:.2f}", "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=400)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(min(sol.y[0].min(), sol.y[1].min(), sol.y[2].min()))
    ok = mn > -1e-6 * sc["params"]["CAin"]
    return ("non-negativity", ok, f"min state = {mn:.3e}", "boundary/limit")


def _chk_limit_feed_equals_reactor(rhs, mod, sim):
    # k=0 and start at feed composition: no reaction, feeding same concentration
    # -> concentrations stay constant even as V grows. Catches a missing dilution term.
    sc = mod.SCENARIOS[0]; p = dict(sc["params"]); p["k"] = 0.0
    y0 = [p["CAin"], p["CBin"], sc["y0"][2]]
    sol = sim(rhs, y0, sc["t_span"], p, n=400)
    if not sol.success:
        return ("limit feed=reactor: C constant", False, "integration failed", "boundary/limit")
    dev = float(max(abs(sol.y[0] - p["CAin"]).max(), abs(sol.y[1] - p["CBin"]).max()))
    ok = dev < 0.01 * max(1.0, p["CAin"])
    return ("limit feed=reactor: C constant", ok, f"max drift = {dev:.3e}", "boundary/limit")


PHYSICS_CHECKS = [_chk_mole_balance, _chk_nonneg, _chk_limit_feed_equals_reactor]
