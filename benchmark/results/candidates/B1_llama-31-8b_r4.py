import numpy as np

def rhs(t, y, params):
    # Read parameters from dict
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

    # Assume constant liquid volume and density
    V_const = np.isclose(V, V)  # True if V is constant (always true)
    
    # Calculate reaction rate k(T)
    T = y[2]  # Temperature in K
    k = k0 * np.exp(-Ea/(R*T))  # Arrhenius rate constant
    
    # Calculate heat generation rate Q_dot
    Q_dot = -dHr * rho * Cp * V * k * y[0]  # Exothermic reaction: dHr < 0
    
    # Calculate jacket cooling term
    T_jacket = Tc  # Coolant temperature in K
    dT_dt = (UA / (rho * Cp * V)) * (T_jacket - T)  # Newton's law of cooling
    
    # Calculate mass balances for A and B
    dCA_dt = (-k * y[0] + F/V) * CAin  # Mass balance for species A
    dCB_dt = k * y[0]  # Mass balance for species B
    
    # Calculate energy balance
    dT_dt = (F/V) * Tin + Q_dot / (rho * Cp * V) - dT_dt  # Energy balance
    
    # Return derivatives of state vector y
    return [dCA_dt, dCB_dt, dT_dt]