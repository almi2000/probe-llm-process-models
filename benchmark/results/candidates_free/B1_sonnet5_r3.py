import numpy as np

STATE = ["C_A", "C_B", "T"]

PMAP = {
    "F": "F", "V": "V", "k0": "k0", "Ea": "Ea", "R": "Rgas", "dHr": "dHr",
    "rho": "rho", "Cp": "Cp", "UA": "UA", "Tin": "Tin", "Tc": "Tc",
    "CAin": "CAin", "CBin": "CBin",
}


def rhs(t, y, params):
    CA, CB, T = y
    F = params["F"]; V = params["V"]; k0 = params["k0"]; Ea = params["Ea"]
    Rgas = params["Rgas"]; dHr = params["dHr"]; rho = params["rho"]; Cp = params["Cp"]
    UA = params["UA"]; Tin = params["Tin"]; Tc = params["Tc"]
    CAin = params["CAin"]; CBin = params["CBin"]

    k = k0 * np.exp(-Ea / (Rgas * T))
    rate = k * CA
    dCA_dt = (F / V) * (CAin - CA) - rate
    dCB_dt = (F / V) * (CBin - CB) + rate
    dT_dt = (F / V) * (Tin - T) + (-dHr) * rate / (rho * Cp) - UA * (T - Tc) / (rho * Cp * V)
    return [dCA_dt, dCB_dt, dT_dt]
