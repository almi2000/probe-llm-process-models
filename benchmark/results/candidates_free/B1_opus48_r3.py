import numpy as np


def rhs(t, y, params):
    ca, cb, temp = y
    F = params["flow_rate"]; V = params["volume"]; k0 = params["pre_exp_factor"]
    Ea = params["activation_energy"]; R = params["gas_constant"]
    dHr = params["reaction_enthalpy"]; rho = params["density"]; Cp = params["heat_capacity"]
    UA = params["heat_transfer_coeff"]; Tin = params["feed_temperature"]
    Tc = params["coolant_temperature"]; CAin = params["feed_conc_A"]; CBin = params["feed_conc_B"]

    k = k0 * np.exp(-Ea / (R * temp))
    r = k * ca
    dca_dt = F / V * (CAin - ca) - r
    dcb_dt = F / V * (CBin - cb) + r
    dT_dt = F / V * (Tin - temp) - (dHr * r) / (rho * Cp) + UA * (Tc - temp) / (rho * Cp * V)
    return [dca_dt, dcb_dt, dT_dt]


STATE = ["C_A", "C_B", "T"]

PMAP = {
    "F": "flow_rate", "V": "volume", "k0": "pre_exp_factor", "Ea": "activation_energy",
    "R": "gas_constant", "dHr": "reaction_enthalpy", "rho": "density", "Cp": "heat_capacity",
    "UA": "heat_transfer_coeff", "Tin": "feed_temperature", "Tc": "coolant_temperature",
    "CAin": "feed_conc_A", "CBin": "feed_conc_B",
}
