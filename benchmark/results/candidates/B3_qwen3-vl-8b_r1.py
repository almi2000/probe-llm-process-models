def rhs(t, y, params):
    # State vector y = [C_A, C_B] in mol/m^3
    C_A, C_B = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k = params['k']  # rate constant (m^3/mol/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    
    # Reaction: 2A -> B, second order in A
    # Volumetric reaction rate: r = k * C_A**2 (mol/m^3/s)
    r = k * C_A**2
    
    # Material balances for A and B
    # dC_A/dt = (F/V)*(CAin - C_A) - r
    # dC_B/dt = (F/V)*(CBin - C_B) + r
    dC_A_dt = (F/V) * (CAin - C_A) - r
    dC_B_dt = (F/V) * (CBin - C_B) + r
    
    return [dC_A_dt, dC_B_dt]