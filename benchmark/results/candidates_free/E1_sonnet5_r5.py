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

    # Net generation rates per species from reactions:
    # R1: 2B -> C + 2E   (consumes 2 B, produces 1 C, 2 E)
    # R2: A -> E         (consumes 1 A, produces 1 E)
    # R3: B -> C + D     (consumes 1 B, produces 1 C, 1 D)
    # R4: B -> A + D     (consumes 1 B, produces 1 A, 1 D)
    gen_A = -r2 + r4
    gen_B = -2.0 * r1 - r3 - r4
    gen_C = r1 + r3
    gen_D = r3 + r4
    gen_E = 2.0 * r1 + r2

    dCA_dt = (F / V) * (CA_in - C_A) + gen_A
    dCB_dt = (F / V) * (CB_in - C_B) + gen_B
    dCC_dt = (F / V) * (CC_in - C_C) + gen_C
    dCD_dt = (F / V) * (CD_in - C_D) + gen_D
    dCE_dt = (F / V) * (CE_in - C_E) + gen_E

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]
