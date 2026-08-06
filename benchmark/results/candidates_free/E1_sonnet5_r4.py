STATE = ["C_A", "C_B", "C_C", "C_D", "C_E"]

PMAP = {
    "F": "F",
    "V": "V",
    "k1": "k1",
    "k2": "k2",
    "k3": "k3",
    "k4": "k4",
    "CAin": "CA_in",
    "CBin": "CB_in",
    "CCin": "CC_in",
    "CDin": "CD_in",
    "CEin": "CE_in",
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

    q = F / V

    dCA_dt = q * (CA_in - C_A) - r2 + r4
    dCB_dt = q * (CB_in - C_B) - 2.0 * r1 - r3 - r4
    dCC_dt = q * (CC_in - C_C) + r1 + r3
    dCD_dt = q * (CD_in - C_D) + r3 + r4
    dCE_dt = q * (CE_in - C_E) + 2.0 * r1 + r2

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
