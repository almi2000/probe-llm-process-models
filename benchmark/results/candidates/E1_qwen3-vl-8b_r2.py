def rhs(t, y, params):
    # State vector y = [C_A, C_B, C_C, C_D, C_E] in mol/m^3
    C_A, C_B, C_C, C_D, C_E = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']
    
    # Reaction rates (mass-action kinetics)
    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B
    
    # Mole balances (accumulation = inflow - outflow + net generation)
    # For each species, dC/dt = (F/V)*(C_in - C_out) + net generation rate
    # Since CSTR is perfectly mixed and outflow concentration = current concentration,
    # outflow = C * F, so net inflow = F*(C_in - C)
    # Net generation: sum of rates * stoichiometric coefficients (negative for consumption, positive for production)
    
    dC_A_dt = (F/V) * (CAin - C_A) - r2 + r4  # A is consumed in R2, produced in R4
    dC_B_dt = (F/V) * (CBin - C_B) - 2*r1 - r2 - r3 + r4  # B consumed in R1 (2), R2, R3; produced in R4
    dC_C_dt = (F/V) * (CCin - C_C) + r1 + r3  # C produced in R1 and R3
    dC_D_dt = (F/V) * (CDin - C_D) + r3  # D produced in R3
    dC_E_dt = (F/V) * (CEin - C_E) + 2*r1 + r2  # E produced in R1 (2) and R2
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]