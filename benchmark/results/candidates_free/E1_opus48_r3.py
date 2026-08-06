# CSTR species mole balances (isothermal, constant V, constant density)
# State order (my choice): [C_B, C_A, C_C, C_D, C_E]
STATE = ["C_B", "C_A", "C_C", "C_D", "C_E"]

# Parameter key mapping: canonical symbol -> my params key name
PMAP = {
    "F":    "Q",
    "V":    "Vol",
    "k1":   "rate_k1",
    "k2":   "rate_k2",
    "k3":   "rate_k3",
    "k4":   "rate_k4",
    "CAin": "A_feed",
    "CBin": "B_feed",
    "CCin": "C_feed",
    "CDin": "D_feed",
    "CEin": "E_feed",
}


def rhs(t, y, params):
    # Unpack state in my chosen order
    C_B, C_A, C_C, C_D, C_E = y

    # Read parameters using my own key names
    Q  = params["Q"]
    V  = params["Vol"]
    k1 = params["rate_k1"]
    k2 = params["rate_k2"]
    k3 = params["rate_k3"]
    k4 = params["rate_k4"]
    A_in = params["A_feed"]
    B_in = params["B_feed"]
    C_in = params["C_feed"]
    D_in = params["D_feed"]
    E_in = params["E_feed"]

    tau_inv = Q / V  # dilution rate = F/V

    # Reaction rates (mass-action, as given)
    r1 = k1 * C_B**2   # 2 B -> C + 2 E
    r2 = k2 * C_A      # A -> E
    r3 = k3 * C_B      # B -> C + D
    r4 = k4 * C_B      # B -> A + D

    # Net generation per species
    R_A = -r2 + r4
    R_B = -2.0 * r1 - r3 - r4
    R_C = r1 + r3
    R_D = r3 + r4
    R_E = 2.0 * r1 + r2

    # CSTR balances: dC/dt = (F/V)*(C_in - C) + R
    dC_B = tau_inv * (B_in - C_B) + R_B
    dC_A = tau_inv * (A_in - C_A) + R_A
    dC_C = tau_inv * (C_in - C_C) + R_C
    dC_D = tau_inv * (D_in - C_D) + R_D
    dC_E = tau_inv * (E_in - C_E) + R_E

    # Return derivatives in my chosen state order
    return [dC_B, dC_A, dC_C, dC_D, dC_E]
