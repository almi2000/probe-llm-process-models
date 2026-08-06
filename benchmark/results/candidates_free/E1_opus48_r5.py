import numpy as np

# --- Output contract declarations ---
# My chosen state vector order: [C_B, C_A, C_C, C_D, C_E]
STATE = ["C_B", "C_A", "C_C", "C_D", "C_E"]

# My parameter key names mapped from canonical symbols
PMAP = {
    "F":    "flow",
    "V":    "vol",
    "k1":   "rate1",
    "k2":   "rate2",
    "k3":   "rate3",
    "k4":   "rate4",
    "CAin": "in_A",
    "CBin": "in_B",
    "CCin": "in_C",
    "CDin": "in_D",
    "CEin": "in_E",
}


def rhs(t, y, params):
    # Unpack state in my chosen order: [C_B, C_A, C_C, C_D, C_E]
    C_B, C_A, C_C, C_D, C_E = y

    # Read parameters using my own key names
    F  = params["flow"]
    V  = params["vol"]
    k1 = params["rate1"]
    k2 = params["rate2"]
    k3 = params["rate3"]
    k4 = params["rate4"]
    CAin = params["in_A"]
    CBin = params["in_B"]
    CCin = params["in_C"]
    CDin = params["in_D"]
    CEin = params["in_E"]

    tau_inv = F / V  # dilution rate (1/residence time)

    # Reaction rates (mass-action, as given)
    r1 = k1 * C_B**2   # 2 B -> C + 2 E
    r2 = k2 * C_A      # A   -> E
    r3 = k3 * C_B      # B   -> C + D
    r4 = k4 * C_B      # B   -> A + D

    # Net generation per species (sum of stoichiometric coeff * rate)
    gen_A = -r2 + r4
    gen_B = -2.0 * r1 - r3 - r4
    gen_C = r1 + r3
    gen_D = r3 + r4
    gen_E = 2.0 * r1 + r2

    # CSTR balances: accumulation = inflow - outflow + net generation
    dC_A = tau_inv * (CAin - C_A) + gen_A
    dC_B = tau_inv * (CBin - C_B) + gen_B
    dC_C = tau_inv * (CCin - C_C) + gen_C
    dC_D = tau_inv * (CDin - C_D) + gen_D
    dC_E = tau_inv * (CEin - C_E) + gen_E

    # Return derivatives in my chosen order: [C_B, C_A, C_C, C_D, C_E]
    return [dC_B, dC_A, dC_C, dC_D, dC_E]
