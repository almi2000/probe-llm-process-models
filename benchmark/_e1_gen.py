"""Explorer: procedurally generate a novel mass-action CSTR network with a built-in
atom-conservation invariant, and find a clean fixed seed for E1.

Species get random pseudo-atom masses; every reaction is atom-balanced (sum of reactant masses ==
sum of product masses), so sum_i m_i*C_i is a reaction invariant -> a real conservation check.
Reaction order is limited to 1 or 2 so rate-constant units stay clean for the L2 check.
"""
from __future__ import annotations
import sys, pathlib, itertools
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import validate

SPECIES = ["A", "B", "C", "D", "E"]


def generate_network(seed, n_reactions=4):
    rng = np.random.default_rng(seed)
    S = len(SPECIES)
    mass = {sp: int(rng.integers(1, 4)) for sp in SPECIES}  # pseudo-atom count 1..3

    def product_options(M, reactant_set):
        # all product multisets (1-2 species, coeff 1..2) with total mass == M, != reactant set
        opts = []
        for r in (1, 2):
            for combo in itertools.combinations(SPECIES, r):
                for coeffs in itertools.product((1, 2), repeat=r):
                    tot = sum(c * mass[s] for s, c in zip(combo, coeffs))
                    if tot != M:
                        continue
                    pset = {s: c for s, c in zip(combo, coeffs)}
                    if pset == reactant_set:
                        continue
                    opts.append(pset)
        return opts

    reactions = []
    tries = 0
    while len(reactions) < n_reactions and tries < 400:
        tries += 1
        order = int(rng.integers(1, 3))  # 1 or 2
        if order == 1:
            r = rng.choice(SPECIES)
            reactants = {r: 1}
        else:
            if rng.random() < 0.5:
                r = rng.choice(SPECIES)
                reactants = {r: 2}
            else:
                a, b = rng.choice(SPECIES, size=2, replace=False)
                reactants = {a: 1, b: 1}
        M = sum(c * mass[s] for s, c in reactants.items())
        opts = product_options(M, reactants)
        if not opts:
            continue
        products = opts[int(rng.integers(0, len(opts)))]
        # avoid duplicate reactions
        sig = (tuple(sorted(reactants.items())), tuple(sorted(products.items())))
        if any(sig == s0 for s0, _ in reactions):
            continue
        k = float(round(rng.uniform(0.03, 0.2), 3))
        reactions.append((sig, {"reactants": reactants, "products": products, "k": k, "order": order}))

    rxns = [r for _, r in reactions]
    # stoichiometry nu[i][j] and feed (feed the two heaviest-fed species)
    fed = list(rng.choice(SPECIES, size=2, replace=False))
    return {"mass": mass, "reactions": rxns, "fed": fed, "seed": seed}


def build_rhs(net):
    mass = net["mass"]; rxns = net["reactions"]

    def rhs(t, y, p):
        y = np.asarray(y, float)
        C = {sp: y[i] for i, sp in enumerate(SPECIES)}
        d = {sp: p["F"] / p["V"] * (p.get(f"C{sp}in", 0.0) - C[sp]) for sp in SPECIES}
        for j, rx in enumerate(rxns):
            r = p[f"k{j+1}"]
            for s, c in rx["reactants"].items():
                r *= C[s] ** c
            for s, c in rx["reactants"].items():
                d[s] -= c * r
            for s, c in rx["products"].items():
                d[s] += c * r
        return [d[sp] for sp in SPECIES]
    return rhs


def params(net):
    p = {"F": 1.0 / 60.0, "V": 1.0}
    for j, rx in enumerate(net["reactions"]):
        p[f"k{j+1}"] = rx["k"]
    for sp in SPECIES:
        p[f"C{sp}in"] = 100.0 if sp in net["fed"] else 0.0
    return p


def evaluate_instance(seed):
    net = generate_network(seed)
    if len(net["reactions"]) < 4:
        return None
    rhs = build_rhs(net); p = params(net)
    y0 = [0.0] * len(SPECIES)
    sol = validate.simulate(rhs, y0, (0.0, 4000.0), p, n=400)
    if not sol.success or sol.y.shape[1] < 5:
        return None
    yend = sol.y[:, -1]
    if np.any(yend < -1e-6) or np.any(~np.isfinite(yend)) or np.max(yend) > 1e6:
        return None
    m = np.array([net["mass"][s] for s in SPECIES])
    inv_end = float(m @ yend)
    inv_feed = float(sum(net["mass"][s] * p[f"C{s}in"] for s in SPECIES))
    cons_ok = abs(inv_end - inv_feed) / inv_feed < 0.01
    active = int(np.sum(yend > 1e-3))
    return {"net": net, "yend": yend, "cons_ok": cons_ok, "active": active,
            "inv": (inv_end, inv_feed)}


def fmt_rxn(rx):
    def side(d): return " + ".join((f"{c} " if c > 1 else "") + s for s, c in d.items())
    return f"{side(rx['reactants'])} -> {side(rx['products'])}   (r=k*{'*'.join(s+('^'+str(c) if c>1 else '') for s,c in rx['reactants'].items())}, k={rx['k']})"


def clean(net):
    # no species shared between a reaction's reactant and product side (reads as real chemistry)
    for rx in net["reactions"]:
        if set(rx["reactants"]) & set(rx["products"]):
            return False
    return True


found = 0
for seed in range(0, 400):
    res = evaluate_instance(seed)
    if res and res["cons_ok"] and res["active"] == 5 and clean(res["net"]):
        net = res["net"]
        print(f"\n=== SEED {seed}  (active=5, clean, cons_ok) ===")
        print("masses:", net["mass"], "| fed:", net["fed"])
        for rx in net["reactions"]:
            print("  ", fmt_rxn(rx))
        print("  yend:", [round(float(v), 2) for v in res["yend"]], "| invariant end/feed:",
              [round(x, 1) for x in res["inv"]])
        found += 1
        if found >= 4:
            break
