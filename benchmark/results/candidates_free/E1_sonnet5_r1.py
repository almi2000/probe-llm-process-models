import numpy as np

# State ordering: A, B, C, D, E concentrations
STATE = ["C_A", "C_B", "C_C", "C_D", "C_E"]

# Map canonical parameter symbols to my own params dict keys
PMAP = {
    "F": "Q",
    "V": "V",
    "k1": "k1",
    "k2": "k2",
    "k3": "k3",
    "k4": "k4",
    "CAin": "cA_in",
    "CBin": "cB_in",
    "CCin": "cC_in",
    "CDin": "cD_in",
    "CEin": "cE_in",
}


def rhs(t, y, params):
    cA, cB, cC, cD, cE = y

    Q = params["Q"]
    V = params["V"]
    k1 = params["k1"]
    k2 = params["k2"]
    k3 = params["k3"]
    k4 = params["k4"]

    cA_in = params["cA_in"]
    cB_in = params["cB_in"]
    cC_in = params["cC_in"]
    cD_in = params["cD_in"]
    cE_in = params["cE_in"]

    # Reaction rates
    r1 = k1 * cB**2      # 2 B -> C + 2 E
    r2 = k2 * cA         # A -> E
    r3 = k3 * cB         # B -> C + D
    r4 = k4 * cB         # B -> A + D

    # Net generation rates per species
    gen_A = -r2 + r4
    gen_B = -2.0 * r1 - r3 - r4
    gen_C = r1 + r3
    gen_D = r3 + r4
    gen_E = 2.0 * r1 + r2

    tau_inv = Q / V

    dcA = tau_inv * (cA_in - cA) + gen_A
    dcB = tau_inv * (cB_in - cB) + gen_B
    dcC = tau_inv * (cC_in - cC) + gen_C
    dcD = tau_inv * (cD_in - cD) + gen_D
    dcE = tau_inv * (cE_in - cE) + gen_E

    return [dcA, dcB, dcC, dcD, dcE]
