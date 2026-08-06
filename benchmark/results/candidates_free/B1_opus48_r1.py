import numpy as np

STATE = ["C_A", "C_B", "T"]

PMAP = {
    "F": "F", "V": "V", "k0": "k0", "Ea": "Ea", "R": "R", "dHr": "dHr",
    "rho": "rho", "Cp": "Cp", "UA": "UA", "Tin": "Tin", "Tc": "Tc",
    "CAin": "CAin", "CBin": "CBin",
}


def rhs(t, y, params):
    C_A, C_B, T = y
    F = params["F"]; V = params["V"]; k0 = params["k0"]; Ea = params["Ea"]
    R = params["R"]; dHr = params["dHr"]; rho = params["rho"]; Cp = params["Cp"]
    UA = params["UA"]; Tin = params["Tin"]; Tc = params["Tc"]
    CAin = params["CAin"]; CBin = params["CBin"]

    k = k0 * np.exp(-Ea / (R * T))
    r = k * C_A
    dC_A = F / V * (CAin - C_A) - r
    dC_B = F / V * (CBin - C_B) + r
    dT = F / V * (Tin - T) - dHr / (rho * Cp) * r + UA / (rho * Cp * V) * (Tc - T)
    return [dC_A, dC_B, dT]
