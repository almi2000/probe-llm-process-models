STATE = ["C_A", "C_B", "C_C", "C_D", "C_E"]

PMAP = {
    "F": "F", "V": "V",
    "k1": "k1", "k2": "k2", "k3": "k3", "k4": "k4",
    "CAin": "CAin", "CBin": "CBin", "CCin": "CCin",
    "CDin": "CDin", "CEin": "CEin",
}


def rhs(t, y, params):
    C_A, C_B, C_C, C_D, C_E = y

    F = params["F"]
    V = params["V"]
    k1 = params["k1"]
    k2 = params["k2"]
    k3 = params["k3"]
    k4 = params["k4"]
    CAin = params["CAin"]
    CBin = params["CBin"]
    CCin = params["CCin"]
    CDin = params["CDin"]
    CEin = params["CEin"]

    tau_inv = F / V

    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B

    dC_A = tau_inv * (CAin - C_A) - r2 + r4
    dC_B = tau_inv * (CBin - C_B) - 2.0 * r1 - r3 - r4
    dC_C = tau_inv * (CCin - C_C) + r1 + r3
    dC_D = tau_inv * (CDin - C_D) + r3 + r4
    dC_E = tau_inv * (CEin - C_E) + 2.0 * r1 + r2

    return [dC_A, dC_B, dC_C, dC_D, dC_E]
