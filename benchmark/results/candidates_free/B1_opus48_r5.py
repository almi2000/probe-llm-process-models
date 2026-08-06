import numpy as np

STATE = ["T", "C_A", "C_B"]

PMAP = {
    "F": "flow_rate", "V": "volume", "k0": "pre_exp_factor", "Ea": "activation_energy",
    "R": "gas_constant", "dHr": "reaction_enthalpy", "rho": "density", "Cp": "heat_capacity",
    "UA": "heat_transfer_coeff", "Tin": "feed_temperature", "Tc": "coolant_temperature",
    "CAin": "feed_conc_A", "CBin": "feed_conc_B",
}


def rhs(t, y, params):
    T, C_A, C_B = y
    F = params["flow_rate"]; V = params["volume"]; k0 = params["pre_exp_factor"]
    Ea = params["activation_energy"]; R = params["gas_constant"]; dHr = params["reaction_enthalpy"]
    rho = params["density"]; Cp = params["heat_capacity"]; UA = params["heat_transfer_coeff"]
    Tin = params["feed_temperature"]; Tc = params["coolant_temperature"]
    CAin = params["feed_conc_A"]; CBin = params["feed_conc_B"]

    k = k0 * np.exp(-Ea / (R * T))
    r = k * C_A
    dC_A = F / V * (CAin - C_A) - r
    dC_B = F / V * (CBin - C_B) + r
    dT = F / V * (Tin - T) - dHr * r / (rho * Cp) - UA * (T - Tc) / (rho * Cp * V)
    return [dT, dC_A, dC_B]
