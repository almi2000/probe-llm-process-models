import numpy as np

def rhs(t, y, params):
    # Constants and input parameters
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # constant liquid volume (m^3)
    k = params['k']  # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet concentration of species A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of species B (mol/m^3)

    # State vector: [C_A, C_B]
    CA, CB = y

    # Assuming no mass transfer between phases
    dCA_dt = -k * CA + F / V * CAin
    dB_dt = k * CA - F / V * CB

    return np.array([dCA_dt, dB_dt])