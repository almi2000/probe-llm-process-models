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
    
    # Calculate rate constant
    k = k0 * np.exp(-Ea / (R * T))
    
    # Material balances
    dCAdt = F/V * (CAin - C_A) - k * C_A  # Species A balance
    dCbdt = F/V * (CBin - C_B) + k * C_A   # Species B balance
    
    # Energy balance
    Q_reactor = -F * rho * Cp * (T - Tin)  # Heat transfer from reactor to coolant
    Q_coolant = UA * (Tc - T)              # Heat transfer from jacket to coolant
    dTdt = (Q_reactor + Q_coolant) / (V * rho * Cp) + dHr * k * C_A / (rho * Cp)
    
    return [dCAdt, dCbdt, dTdt]