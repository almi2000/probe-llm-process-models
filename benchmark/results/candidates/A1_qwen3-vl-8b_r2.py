def rhs(t, y, params):
    # State vector: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k = params['k']  # rate constant (1/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    
    # Assumptions:
    # - Perfect mixing and constant volume (V)
    # - Irreversible first-order reaction: A -> B with rate constant k
    # - Isothermal and constant density (so no density change affects concentrations)
    # - No other reactions or species
    # - Steady-state mass balance for A and B
    
    # Mass balance for A: d(C_A)/dt = (F/V)*(CAin - C_A) - k*C_A
    dC_A_dt = (F/V) * (CAin - C_A) - k * C_A
    
    # Mass balance for B: d(C_B)/dt = (F/V)*(CBin - C_B) + k*C_A
    dC_B_dt = (F/V) * (CBin - C_B) + k * C_A
    
    return [dC_A_dt, dC_B_dt]