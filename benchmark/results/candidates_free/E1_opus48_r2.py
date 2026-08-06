import numpy as np

STATE = ["C_A", "C_B", "C_C", "C_D", "C_E"]

PMAP = {
    "F": "F", "V": "V",
    "k1": "k1", "k2": "k2", "k3": "k3", "k4": "k4",
    "CAin": "CA_in", "CBin": "CB_in", "CCin": "CC_in",
    "CDin": "CD_in", "CEin": "CE_in",
}


def rhs(t, y, params):
    C_A, C_B, C_C, C_D, C_E = y

    F = params["F"]
    V = params["V"]
    k1 = params["k1"]
    k2 = params["k2"]
    k3 = params["k3"]
    k4 = params["k4"]
    CA_in = params["CA_in"]
    CB_in = params["CB_in"]
    CC_in = params["CC_in"]
    CD_in = params["CD_in"]
    CE_in = params["CE_in"]

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    tau_inv = F / V

    dC_A = tau_inv * (CA_in - C_A) - r2 + r4
    dC_B = tau_inv * (CB_in - C_B) - 2.0 * r1 - r3 - r4
    dC_C = tau_inv * (CC_in - C_C) + r1 + r3
    dC_D = tau_inv * (CD_in - C_D) + r3 + r4
    dC_E = tau_inv * (CE_in - C_E) + 2.0 * r1 + r2

    return [dC_A, dC_B, dC_C, dC_D, dC_E]
