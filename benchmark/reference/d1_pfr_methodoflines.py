"""Reference problem D1 - dynamic plug-flow reactor (PFR) by the method of lines.

A distributed-parameter unit: an isothermal PFR in which A -> B (first order, rate k*C_A) is
convected at constant interstitial velocity u along a tube of length L. The governing PDEs

    dC_A/dt = -u dC_A/dz - k C_A,     dC_B/dt = -u dC_B/dz + k C_A,
    inlet boundary  C_A(0,t) = CAin,  C_B(0,t) = CBin

are discretized in space on N = 20 equal cell-centered nodes (spacing dz = L/N) with a
first-order upwind (backward) difference for the convective term (flow in +z), giving a system of
2N ODEs for scipy.integrate.solve_ivp. State ordering is A-block then B-block:

    y = [C_A(node 0), ..., C_A(node N-1), C_B(node 0), ..., C_B(node N-1)]

Node 0 uses the inlet value as its upwind neighbour (C_A[-1] := CAin, C_B[-1] := CBin). The
reference infers N from len(y)//2 so it is agnostic to how the candidate lays out the constant.
"""
from __future__ import annotations

import numpy as np

ID = "D1"
TITLE = "Dynamic PFR, method of lines (convection-reaction PDE)"
STAGE = "D"

N = 20  # number of spatial nodes (fixed by the contract)

PROMPT = (
    "A tubular plug-flow reactor (PFR) of length L carries an isothermal liquid at constant "
    "interstitial velocity u in the +z direction. Species A undergoes an irreversible first-order "
    "reaction A -> B with rate k*C_A. The governing equations are the convection-reaction PDEs "
    "dC_A/dt = -u*dC_A/dz - k*C_A and dC_B/dt = -u*dC_B/dz + k*C_A, with inlet boundary conditions "
    "C_A(0,t)=CAin and C_B(0,t)=CBin. Discretize space into N=20 equal cell-centered nodes with "
    "spacing dz=L/N and use a FIRST-ORDER UPWIND (backward) finite difference for the convective "
    "term dC/dz at node i, i.e. (C_i - C_{i-1})/dz, taking the inlet value as the upwind neighbour "
    "of node 0 (C_A[-1]=CAin, C_B[-1]=CBin).\n\n"
    "Provide a Python function `rhs(t, y, params)` for scipy.integrate.solve_ivp returning the 2N "
    "time derivatives. Use the state vector y = [C_A at nodes 0..N-1, then C_B at nodes 0..N-1] "
    "(all mol/m^3) in this exact order. Read parameters from the dict `params` with keys u, L, k, "
    "CAin, CBin (SI units). State any assumptions you make."
)

STATE_NAMES = [f"C_A_{i}" for i in range(N)] + [f"C_B_{i}" for i in range(N)]
STATE_UNITS = ["mol/m^3"] * (2 * N)
PARAM_UNITS = {"u": "m/s", "L": "m", "k": "1/s", "CAin": "mol/m^3", "CBin": "mol/m^3"}


def rhs(t, y, p):
    y = np.asarray(y, dtype=float)
    n = len(y) // 2
    C_A = y[:n]
    C_B = y[n:]
    dz = p["L"] / n
    u, k = p["u"], p["k"]
    # upwind neighbours (node -1 is the inlet boundary value)
    A_left = np.empty(n); A_left[0] = p["CAin"]; A_left[1:] = C_A[:-1]
    B_left = np.empty(n); B_left[0] = p["CBin"]; B_left[1:] = C_B[:-1]
    dC_A = -u * (C_A - A_left) / dz - k * C_A
    dC_B = -u * (C_B - B_left) / dz + k * C_A
    return np.concatenate([dC_A, dC_B]).tolist()


def _y0():
    return [0.0] * (2 * N)


_BASE = {"u": 0.1, "L": 1.0, "k": 0.2, "CAin": 100.0, "CBin": 0.0}

SCENARIOS = [
    {"name": "base", "y0": _y0(), "t_span": (0.0, 120.0), "params": dict(_BASE)},
    {"name": "faster flow", "y0": _y0(), "t_span": (0.0, 120.0),
     "params": dict(_BASE, u=0.2, k=0.3, CAin=150.0)},
]

FINGERPRINT_RANGES = {
    "states": [(0.0, 120.0)] * (2 * N),
    "params": {"u": (0.05, 0.5), "L": (0.5, 2.0), "k": (0.05, 0.5),
               "CAin": (50.0, 200.0), "CBin": (0.0, 20.0)},
    "t_max": 1.0,
}


def _sim_ss(rhs, mod, sim, params):
    p = params
    t_ss = 15.0 * p["L"] / p["u"]  # ~15 residence times
    return sim(rhs, _y0(), (0.0, t_ss), p, n=600)


def _chk_conservation(rhs, mod, sim):
    # For A -> B, C_A + C_B is convected but not created/destroyed, so at steady state every node
    # satisfies C_A_i + C_B_i = CAin + CBin (the inlet total, carried through the tube).
    p = dict(mod.SCENARIOS[0]["params"])
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("A+B conserved along tube @SS", False, "integration failed", "conservation-violation")
    n = sol.y.shape[0] // 2
    totals = sol.y[:n, -1] + sol.y[n:, -1]
    target = p["CAin"] + p["CBin"]
    worst = float(np.max(np.abs(totals - target)) / target)
    ok = worst < 0.02
    return ("A+B = inlet total at every node @SS", ok, f"max rel dev {worst:.3e}",
            "conservation-violation")


def _chk_nonneg(rhs, mod, sim):
    sc = mod.SCENARIOS[0]
    sol = sim(rhs, sc["y0"], sc["t_span"], sc["params"], n=400)
    if not sol.success:
        return ("non-negativity", False, "integration failed", "boundary/limit")
    mn = float(sol.y.min())
    ok = mn > -1e-6 * sc["params"]["CAin"]
    return ("non-negativity (all C>=0)", ok, f"min C={mn:.3e}", "boundary/limit")


def _chk_limit_noreaction(rhs, mod, sim):
    # k=0: pure convection washes the inlet through, so at steady state every node -> inlet value.
    p = dict(mod.SCENARIOS[0]["params"]); p["k"] = 0.0; p["CBin"] = 10.0
    sol = _sim_ss(rhs, mod, sim, p)
    if not sol.success:
        return ("limit k=0 -> inlet everywhere", False, "integration failed", "boundary/limit")
    n = sol.y.shape[0] // 2
    ca_out, cb_out = float(sol.y[n - 1, -1]), float(sol.y[2 * n - 1, -1])
    ok = abs(ca_out - p["CAin"]) / p["CAin"] < 0.02 and abs(cb_out - p["CBin"]) / (p["CBin"]) < 0.05
    return ("limit k=0: outlet -> inlet", ok, f"CA_out={ca_out:.2f} (CAin={p['CAin']:.0f}), "
            f"CB_out={cb_out:.2f} (CBin={p['CBin']:.0f})", "boundary/limit")


PHYSICS_CHECKS = [_chk_conservation, _chk_nonneg, _chk_limit_noreaction]
