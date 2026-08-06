import numpy as np

# State ordering chosen by me: [temperature, concentration of A, concentration of B]
STATE = ["T", "C_A", "C_B"]

PMAP = {
    "F": "flow_rate", "V": "volume", "k0": "pre_exp_factor", "Ea": "activation_energy",
    "R": "gas_const", "dHr": "rxn_enthalpy", "rho": "density", "Cp": "heat_capacity",
    "UA": "cooling_UA", "Tin": "feed_temp", "Tc": "coolant_temp",
    "CAin": "feed_conc_A", "CBin": "feed_conc_B",
}


def rhs(t, y, params):
    T, C_A, C_B = y
    F = params["flow_rate"]; V = params["volume"]; k0 = params["pre_exp_factor"]
    Ea = params["activation_energy"]; R = params["gas_const"]; dHr = params["rxn_enthalpy"]
    rho = params["density"]; Cp = params["heat_capacity"]; UA = params["cooling_UA"]
    Tin = params["feed_temp"]; Tc = params["coolant_temp"]
    CAin = params["feed_conc_A"]; CBin = params["feed_conc_B"]

    k = k0 * np.exp(-Ea / (R * T))
    r = k * C_A
    dCA_dt = F / V * (CAin - C_A) - r
    dCB_dt = F / V * (CBin - C_B) + r
    dT_dt = F / V * (Tin - T) + (-dHr) * r / (rho * Cp) + UA * (Tc - T) / (rho * Cp * V)
    return [dT_dt, dCA_dt, dCB_dt]
