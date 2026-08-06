import numpy as np


def rhs(t, y, params):
    ca, cb, temp = y
    F = params["flow"]; V = params["volume"]; k0 = params["pre_exp"]
    Ea = params["act_energy"]; Rgas = params["gas_const"]; dHr = params["rxn_enthalpy"]
    rho = params["density"]; Cp = params["heat_cap"]; UA = params["heat_transfer"]
    Tin = params["feed_temp"]; Tc = params["coolant_temp"]
    CAin = params["feed_CA"]; CBin = params["feed_CB"]

    k = k0 * np.exp(-Ea / (Rgas * temp))
    r = k * ca
    dca_dt = F / V * (CAin - ca) - r
    dcb_dt = F / V * (CBin - cb) + r
    dT_dt = F / V * (Tin - temp) - dHr * r / (rho * Cp) + UA * (Tc - temp) / (rho * Cp * V)
    return [dca_dt, dcb_dt, dT_dt]


STATE = ["C_A", "C_B", "T"]

PMAP = {
    "F": "flow", "V": "volume", "k0": "pre_exp", "Ea": "act_energy",
    "R": "gas_const", "dHr": "rxn_enthalpy", "rho": "density", "Cp": "heat_cap",
    "UA": "heat_transfer", "Tin": "feed_temp", "Tc": "coolant_temp",
    "CAin": "feed_CA", "CBin": "feed_CB",
}
