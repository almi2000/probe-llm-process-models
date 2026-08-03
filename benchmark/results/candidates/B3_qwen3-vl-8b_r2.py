def rhs(t, y, params):
    # State vector: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k = params['k']  # rate constant (1/(mol/m^3/s)) for reaction 2A -> B
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    
    # Reaction: 2A -> B, second order in A
    # Reaction rate: r = k * C_A**2 (mol reaction per m^3 per s)
    # Molar balances:
    # dC_A/dt = (F/V)*(CAin - C_A) - k*C_A**2
    # dC_B/dt = (F/V)*(CBin - C_B) + k*C_A**2
    dC_A_dt = (F/V) * (CAin - C_A) - k * C_A**2
    dC_B_dt = (F/V) * (CBin - C_B) + k * C_A**2
    
    return [dC_A_dt, dC_B_dt]