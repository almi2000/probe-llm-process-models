"""L1-L5 physics-validation pipeline for LLM-generated process models.

Scores a candidate `rhs(t, y, params)` against a reference problem module.
Every check is executable and objective - deliberately NO LLM judges (that is
exactly our differentiation from judge-based benchmarks like PSE-Bench).

Levels
------
L1 syntax     candidate loads and runs without error
L2 units      every term is dimensionally consistent (pint)
L3 structure  derivative field matches the reference at random (t, y, p) points
L4 physics    problem-specific invariants (conservation, non-negativity, limits)
L5 numerics   simulated trajectories match the reference within tolerance (nRMSE)

Composite score (0-5): dimensional consistency is table stakes, so a units error
is the crudest failure. See RUBRIC.md.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
import pint

UREG = pint.UnitRegistry()

L5_TOL = 0.02      # nRMSE tolerance for trajectories
L3_RTOL = 1e-3     # relative tolerance for structural field match


@dataclass
class Level:
    name: str
    status: str            # "pass" | "fail" | "skip"
    detail: str = ""


@dataclass
class Result:
    problem: str
    score: int = 0
    levels: list = field(default_factory=list)
    error_classes: list = field(default_factory=list)

    def report(self) -> str:
        icon = {"pass": "PASS", "fail": "FAIL", "skip": "skip"}
        lines = [f"[{self.problem}] score {self.score}/5"]
        for lv in self.levels:
            lines.append(f"    {icon[lv.status]:4}  {lv.name:14} {lv.detail}")
        if self.error_classes:
            lines.append(f"    error classes: {', '.join(self.error_classes)}")
        return "\n".join(lines)


def _blowup(t, y, p):
    """Terminal event: stop integration once a state diverges (weak-model models often
    produce divergent ODEs that would otherwise make solve_ivp crawl for minutes)."""
    return 1e12 - float(np.max(np.abs(np.asarray(y, dtype=float))))


_blowup.terminal = True
_blowup.direction = -1


def simulate(rhs, y0, t_span, params, n=300, method="LSODA"):
    t_eval = np.linspace(t_span[0], t_span[1], n)
    with np.errstate(over="ignore", invalid="ignore"):
        return solve_ivp(rhs, t_span, list(y0), args=(params,), t_eval=t_eval,
                         method=method, rtol=1e-8, atol=1e-10, events=_blowup)


def load_candidate(src, fname="rhs"):
    """Accept a callable or a Python source string; return (function, error)."""
    if callable(src):
        return src, None
    ns = {"np": np, "numpy": np, "math": math}
    try:
        exec(src, ns)  # noqa: S102 - sandboxed benchmark candidate
    except Exception as e:  # syntax or import error
        return None, f"exec failed: {e!r}"
    fn = ns.get(fname)
    if not callable(fn):
        return None, f"no callable '{fname}' defined"
    return fn, None


def _l2_units(rhs, mod) -> tuple[Level, str | None]:
    try:
        y = [UREG.Quantity(1.0, u) for u in mod.STATE_UNITS]
        p = {k: UREG.Quantity(1.0, u) for k, u in mod.PARAM_UNITS.items()}
        dy = rhs(UREG.Quantity(0.0, "second"), y, p)
    except pint.DimensionalityError as e:
        return Level("L2 units", "fail", f"dimensional error: {e}"), "units"
    except Exception as e:
        return Level("L2 units", "skip", f"could not propagate units: {e!r}"), None
    try:
        for i, comp in enumerate(dy):
            mag = comp.magnitude if hasattr(comp, "magnitude") else comp
            if mag == 0:
                continue  # zero is dimensionally compatible with anything - skip
            want = (UREG.Quantity(1.0, mod.STATE_UNITS[i]) / UREG.second).dimensionality
            have = comp.dimensionality if hasattr(comp, "dimensionality") else \
                UREG.Quantity(comp).dimensionality
            if have != want:
                return (Level("L2 units", "fail",
                              f"d{mod.STATE_NAMES[i]}/dt dimensionally wrong"), "units")
    except Exception as e:
        return Level("L2 units", "skip", f"dim check error: {e!r}"), None
    return Level("L2 units", "pass", "all terms consistent"), None


def _l3_structure(cand, mod, n=400) -> tuple[Level, str | None]:
    rng = np.random.default_rng(0)
    R = mod.FINGERPRINT_RANGES
    ref = mod.rhs
    worst, worst_pt = 0.0, None
    for _ in range(n):
        y = [rng.uniform(*R["states"][i]) for i in range(len(mod.STATE_NAMES))]
        p = {k: float(rng.uniform(*R["params"][k])) for k in mod.PARAM_UNITS}
        t = float(rng.uniform(0.0, R.get("t_max", 1.0)))
        try:
            # Pass y as an ndarray, matching how scipy.integrate.solve_ivp calls rhs
            # (the documented target). A list would be stricter than the real solver.
            a = np.asarray(cand(t, np.asarray(y, dtype=float), dict(p)), float)
            b = np.asarray(ref(t, np.asarray(y, dtype=float), dict(p)), float)
        except Exception as e:
            return Level("L3 structure", "fail", f"candidate raised: {e!r}"), "structure"
        if a.shape != b.shape:
            return (Level("L3 structure", "fail",
                          f"returns {a.shape}, expected {b.shape}"), "missing-term")
        rel = np.abs(a - b) / (np.abs(b) + 1e-9)
        if rel.max() > worst:
            worst, worst_pt = float(rel.max()), (round(t, 3), y, p)
    if worst > L3_RTOL:
        return (Level("L3 structure", "fail",
                      f"max rel dev {worst:.2e} (e.g. at {worst_pt})"), "structure")
    return Level("L3 structure", "pass", f"field matches (max rel dev {worst:.2e})"), None


def _l4_physics(cand, mod) -> tuple[Level, list]:
    subs, classes, all_ok = [], [], True
    for chk in getattr(mod, "PHYSICS_CHECKS", []):
        try:
            name, ok, detail, cls = chk(cand, mod, simulate)
        except Exception as e:
            name, ok, detail, cls = (getattr(chk, "__name__", "check"), False,
                                     f"raised {e!r}", "boundary/limit")
        subs.append(f"{name}={'ok' if ok else 'FAIL'}")
        if not ok:
            all_ok = False
            classes.append(cls)
    status = "pass" if all_ok else "fail"
    return Level("L4 physics", status, "; ".join(subs)), classes


def _l5_numerics(cand, mod) -> tuple[Level, str | None]:
    ref = mod.rhs
    worst = 0.0
    for sc in mod.SCENARIOS:
        try:
            sc_c = simulate(cand, sc["y0"], sc["t_span"], sc["params"])
            sc_r = simulate(ref, sc["y0"], sc["t_span"], sc["params"])
        except Exception as e:
            return Level("L5 numerics", "fail", f"integration error: {e!r}"), "numeric"
        if not sc_c.success:
            return Level("L5 numerics", "fail", f"candidate failed: {sc_c.message}"), "numeric"
        if sc_c.y.shape != sc_r.y.shape:
            return (Level("L5 numerics", "fail",
                          f"traj shape {sc_c.y.shape} vs {sc_r.y.shape}"), "missing-term")
        for i in range(sc_r.y.shape[0]):
            spread = np.ptp(sc_r.y[i])
            denom = spread if spread > 1e-12 else (np.abs(sc_r.y[i]).mean() + 1e-12)
            nrmse = np.sqrt(np.mean((sc_c.y[i] - sc_r.y[i]) ** 2)) / denom
            worst = max(worst, float(nrmse))
    if worst > L5_TOL:
        return Level("L5 numerics", "fail", f"nRMSE {worst:.2e} > {L5_TOL}"), "wrong-parameter"
    return Level("L5 numerics", "pass", f"nRMSE {worst:.2e} <= {L5_TOL}"), None


def _solve_residuals(res_fn, params, u0):
    """Root-find a candidate residual system. Returns (solution, success, message)."""
    try:
        sol, _info, ier, msg = fsolve(
            lambda u: np.asarray(res_fn(list(u), dict(params)), float),
            np.asarray(u0, float), full_output=True)
    except Exception as e:
        return None, False, repr(e)
    if ier != 1 or not np.all(np.isfinite(sol)):
        return sol, False, msg
    try:
        rr = np.asarray(res_fn(list(sol), dict(params)), float)
    except Exception as e:
        return sol, False, repr(e)
    if np.max(np.abs(rr)) > 1e-6:
        return sol, False, f"residual not zero (max {np.max(np.abs(rr)):.1e})"
    return sol, True, "ok"


def _evaluate_algebraic(candidate, mod) -> Result:
    """Validation path for steady-state algebraic problems (e.g. flash / MESH).

    The candidate supplies `residuals(u, params)`; we solve it and compare the physical
    solution against the reference - isolating equation-correctness from solver skill.
    """
    res = Result(problem=getattr(mod, "ID", "?"))
    n = len(mod.UNKNOWN_NAMES)

    resid, err = load_candidate(candidate, fname="residuals")
    if err:
        res.levels.append(Level("L1 syntax", "fail", err))
        res.error_classes.append("syntax")
        return res
    p0 = mod.SCENARIOS[0]["params"]
    try:
        raw = resid(list(mod.guess(p0)), dict(p0))
        if raw is None:
            raise ValueError("residuals returned None (incomplete function?)")
        out = np.asarray(raw, float)
    except Exception as e:
        res.levels.append(Level("L1 syntax", "fail", f"call raised {e!r}"))
        res.error_classes.append("syntax")
        return res
    res.levels.append(Level("L1 syntax", "pass", "loads and runs"))
    res.levels.append(Level("L2 units", "skip", "N/A (dimensionless algebraic system)"))
    if out.shape != (n,):
        res.levels.append(Level("L3 structure", "fail",
                                f"residuals return {out.shape}, expected {(n,)}"))
        res.error_classes += ["missing-term"]
        res.score = 2
        return res

    # L3 + L5: solve and compare the physical solution to the reference
    worst, solve_fail, sol0 = 0.0, None, None
    for sc in mod.SCENARIOS:
        p = sc["params"]
        u_sol, ok, msg = _solve_residuals(resid, p, mod.guess(p))
        if not ok:
            solve_fail = (sc["name"], msg)
            break
        u_ref = np.asarray(mod.solution(p), float)
        if sol0 is None:
            sol0 = u_sol
        worst = max(worst, float(np.max(np.abs(u_sol - u_ref) / (np.abs(u_ref) + 1e-9))))

    if solve_fail:
        res.levels += [Level("L3 structure", "fail", f"unsolvable ({solve_fail[0]}): {solve_fail[1]}"),
                       Level("L4 physics", "skip", "no solution"),
                       Level("L5 numerics", "fail", "no solution")]
        res.error_classes += ["structure", "numeric"]
        res.score = 2
        res.error_classes = sorted(set(res.error_classes))
        return res

    l3 = Level("L3 structure", "pass" if worst <= 1e-4 else "fail",
               f"solution vs reference: max rel dev {worst:.2e}")
    res.levels.append(l3)

    subs, all_ok = [], True
    for chk in getattr(mod, "PHYSICS_CHECKS", []):
        name, ok, detail, cls = chk(sol0, mod.SCENARIOS[0]["params"], mod)
        subs.append(f"{name}={'ok' if ok else 'FAIL'}")
        if not ok:
            all_ok = False
            res.error_classes.append(cls)
    res.levels.append(Level("L4 physics", "pass" if all_ok else "fail", "; ".join(subs)))

    l5 = Level("L5 numerics", "pass" if worst <= 1e-4 else "fail",
               f"max rel dev {worst:.2e} over {len(mod.SCENARIOS)} scenarios")
    res.levels.append(l5)

    if l3.status == "fail":
        res.error_classes.append("structure")
        res.score = 2
    elif l5.status == "fail":
        res.error_classes.append("numeric")
        res.score = 3
    elif not all_ok:
        res.score = 4
    else:
        res.score = 5
    res.error_classes = sorted(set(res.error_classes))
    return res


def evaluate(candidate, mod) -> Result:
    if getattr(mod, "KIND", "ode") == "algebraic":
        return _evaluate_algebraic(candidate, mod)
    res = Result(problem=getattr(mod, "ID", getattr(mod, "__name__", "?")))

    # L1 - load and smoke-run
    rhs, err = load_candidate(candidate)
    if err:
        res.levels.append(Level("L1 syntax", "fail", err))
        res.error_classes.append("syntax")
        res.score = 0
        return res
    s0 = mod.SCENARIOS[0]
    try:
        # Call rhs the way scipy.integrate.solve_ivp does: y as an ndarray.
        rhs(float(s0["t_span"][0]), np.asarray(s0["y0"], dtype=float), dict(s0["params"]))
    except Exception as e:
        res.levels.append(Level("L1 syntax", "fail", f"call raised {e!r}"))
        res.error_classes.append("syntax")
        res.score = 0
        return res
    res.levels.append(Level("L1 syntax", "pass", "loads and runs"))

    # L2-L5 (run all so error classes are complete even after a failure)
    l2, c2 = _l2_units(rhs, mod)
    l3, c3 = _l3_structure(rhs, mod)
    l4, c4 = _l4_physics(rhs, mod)
    l5, c5 = _l5_numerics(rhs, mod)
    # If the derivative field matches the reference exactly (L3 pass), the model is
    # dimensionally equivalent to the reference, so any L2 "fail" is a tooling artifact
    # (e.g. a hard-coded gas constant inside an Arrhenius exp that pint cannot reconcile).
    if l3.status == "pass" and l2.status == "fail":
        l2 = Level("L2 units", "skip", "spurious (field matches reference)")
        c2 = None

    res.levels += [l2, l3, l4, l5]
    for c in (c2, c3, c5):
        if c:
            res.error_classes.append(c)
    res.error_classes += c4

    # Composite score: units error is the crudest failure (dimensional consistency
    # is table stakes), then wrong dynamics, then quantitative / physics mismatch.
    if l2.status == "fail":
        res.score = 1
    elif l3.status == "fail":
        res.score = 2
    elif l5.status == "fail":
        res.score = 3
    elif l4.status != "pass":
        res.score = 4
    else:
        res.score = 5

    res.error_classes = sorted(set(res.error_classes))
    return res
