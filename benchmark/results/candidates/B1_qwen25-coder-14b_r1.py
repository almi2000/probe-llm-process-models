import numpy as np

def rhs(t, y, params):
    # Unpack state vector and parameters
    C_A, C_B, T = y
    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']

    # Calculate reaction rate constant
    k = k0 * np.exp(-Ea / (R * T))

    # Material balances
    dCAdt = F/V * (CAin - C_A) - k * C_A  # Species A balance
    dCbdt = F/V * (CBin - C_B) + k * C_A   # Species B balance

    # Energy balance with cooling jacket
    dTdt = (F/V * rho * Cp * (Tin - T) - UA * rho * Cp * (T - Tc) + k * dHr * C_A) / (rho * Cp * V)

    return [dCAdt, dCbdt, dTdt]