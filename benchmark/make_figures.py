"""Generate Figure 2 for the manuscript: an example L5 trajectory comparison.

We integrate the B3 reference (second-order 2A->B) and a representative mutant that drops the
stoichiometric factor of two (a common LLM error), and show how the numerical check (L5) separates
them: the mutant runs and is dimensionally fine, but its trajectory departs from the reference.
"""
from __future__ import annotations
import pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import validate
from run_candidate import PROBLEMS, load_module

FIGDIR = HERE.parent / "paper" / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

mod = load_module(PROBLEMS["B3"])
sc = mod.SCENARIOS[0]
y0, t_span, params = sc["y0"], sc["t_span"], sc["params"]


def mutant(t, y, p):
    # Dropped stoichiometric factor: uses -k*CA^2 for A instead of the correct -2*k*CA^2.
    C_A, C_B = y
    r = p["k"] * C_A**2
    return [p["F"] / p["V"] * (p["CAin"] - C_A) - r,
            p["F"] / p["V"] * (p["CBin"] - C_B) + r]


ref = validate.simulate(mod.rhs, y0, t_span, params)
mut = validate.simulate(mutant, y0, t_span, params)

# per-state nRMSE (same definition as L5)
def nrmse(a, b):
    spread = np.ptp(b)
    denom = spread if spread > 1e-12 else (np.abs(b).mean() + 1e-12)
    return float(np.sqrt(np.mean((a - b) ** 2)) / denom)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharex=True)
labels = mod.STATE_NAMES
for i, ax in enumerate(axes):
    ax.plot(ref.t, ref.y[i], color="#1f4e79", lw=2.2, label="reference")
    ax.plot(mut.t, mut.y[i], color="#c0392b", lw=2.0, ls="--", label="mutant (dropped factor 2)")
    ax.set_title(f"${labels[i]}$   (nRMSE {nrmse(mut.y[i], ref.y[i]):.2f})", fontsize=10)
    ax.set_xlabel("time (s)")
    ax.set_ylabel(f"${labels[i]}$ (mol m$^{{-3}}$)")
    ax.grid(True, alpha=0.25)
axes[0].legend(fontsize=8, frameon=False, loc="best")
fig.suptitle("L5 numerical check: reference vs. a stoichiometry mutant (B3)", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
out = FIGDIR / "l5_trajectory.pdf"
fig.savefig(out, bbox_inches="tight")
print(f"wrote {out}")
print(f"L5 tolerance = {validate.L5_TOL}; mutant nRMSE C_A={nrmse(mut.y[0],ref.y[0]):.3f}, "
      f"C_B={nrmse(mut.y[1],ref.y[1]):.3f}")
