"""Reference problem C1 - isothermal binary flash (vapour-liquid equilibrium, MESH).

ALGEBRAIC problem (KIND='algebraic'): the candidate supplies `residuals(u, params)`
encoding the flash equations; the pipeline root-finds it and compares the physical
solution to the reference.

Unknowns  u = [psi, x_A, y_A]  with psi = V/F the vapour fraction (feed basis 1 mol),
x_A liquid mole fraction of A, y_A vapour mole fraction of A. xB = 1-x_A, yB = 1-y_A.

MESH (constant K-values K_A, K_B):
    equilibrium A:      y_A       = K_A * x_A
    equilibrium B:      1 - y_A   = K_B * (1 - x_A)
    component balance A: z_A      = psi*y_A + (1-psi)*x_A      (from F z = V y + L x, F=V+L)
"""
from __future__ import annotations

ID = "C1"
TITLE = "Isothermal binary flash (VLE / MESH, algebraic)"
STAGE = "C"
KIND = "algebraic"

PROMPT = (
    "An isothermal flash drum separates a binary feed of components A and B into a vapour "
    "stream and a liquid stream that leave in equilibrium. On a feed basis of 1 mol, the "
    "feed mole fraction of A is zA (so zB = 1 - zA). At the drum temperature and pressure "
    "the vapour-liquid equilibrium K-values are constant: y_i = K_i * x_i with K_A, K_B "
    "given. Let psi = V/F be the vapour fraction, x_A the liquid mole fraction of A and "
    "y_A the vapour mole fraction of A.\n\n"
    "Provide a Python function `residuals(u, params)` returning a list of THREE residuals "
    "(each zero at the solution) for the unknown vector u = [psi, x_A, y_A]. Read zA, K_A, "
    "K_B from the dict `params`. Encode the vapour-liquid equilibrium and the component "
    "material balance (use xB = 1 - x_A and yB = 1 - y_A). State any assumptions you make."
)

UNKNOWN_NAMES = ["psi", "x_A", "y_A"]
PARAM_UNITS = {"zA": "dimensionless", "K_A": "dimensionless", "K_B": "dimensionless"}


def residuals(u, p):
    psi, xA, yA = u
    return [
        yA - p["K_A"] * xA,                 # equilibrium A
        (1.0 - yA) - p["K_B"] * (1.0 - xA), # equilibrium B
        p["zA"] - (psi * yA + (1.0 - psi) * xA),  # component balance A
    ]


def solution(p):
    KA, KB, zA = p["K_A"], p["K_B"], p["zA"]
    xA = (1.0 - KB) / (KA - KB)
    yA = KA * xA
    psi = (zA - xA) / (yA - xA)
    return [psi, xA, yA]


def guess(p):
    return [0.5, p["zA"], p["zA"]]


SCENARIOS = [
    {"name": "base", "params": {"zA": 0.5, "K_A": 2.0, "K_B": 0.5}},
    {"name": "A-rich feed", "params": {"zA": 0.7, "K_A": 2.5, "K_B": 0.4}},
]


# ---- algebraic physics checks: (solution, params, mod) -> (name, ok, detail, class) ----
def _chk_bounds(u, p, mod):
    psi, xA, yA = u
    ok = (-1e-9 <= psi <= 1 + 1e-9) and (0 <= xA <= 1) and (0 <= yA <= 1)
    return ("bounds 0<=psi,x,y<=1", ok, f"psi={psi:.3f}, xA={xA:.3f}, yA={yA:.3f}",
            "boundary/limit")


def _chk_component_balance(u, p, mod):
    psi, xA, yA = u
    lhs = psi * yA + (1.0 - psi) * xA
    ok = abs(lhs - p["zA"]) < 1e-4
    return ("component balance zA=psi*yA+(1-psi)*xA", ok, f"{lhs:.4f} vs zA={p['zA']:.4f}",
            "conservation-violation")


def _chk_equilibrium(u, p, mod):
    psi, xA, yA = u
    ok = abs(yA - p["K_A"] * xA) < 1e-4 and abs((1 - yA) - p["K_B"] * (1 - xA)) < 1e-4
    return ("equilibrium y=K*x (both)", ok, f"yA={yA:.4f} vs K_A*xA={p['K_A'] * xA:.4f}",
            "structure")


PHYSICS_CHECKS = [_chk_bounds, _chk_component_balance, _chk_equilibrium]
