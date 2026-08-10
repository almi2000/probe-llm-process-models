def rhs(t, y, params):
    # Unpack state vector and parameters
    C_A, C_B, C_C, C_D, C_E = y
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']
    
    # Rate laws
    r1 = k1 * C_B**2  # R1: 2 B -> C + 2 E
    r2 = k2 * C_A     # R2: A -> E
    r3 = k3 * C_B     # R3: B -> C + D
    r4 = k4 * C_B     # R4: B -> A + D
    
    # Species balances (accumulation = inflow - outflow + net generation)
    dC_A_dt = F/V * (CAin - C_A) - r2 + r4  # Net production of A from R4, consumption in R2
    dC_B_dt = F/V * (CBin - C_B) - 2*r1 - r3 - r4  # Consumption by all B reactions
    dC_C_dt = F/V * (CCin - C_C) + r1 + r3  # Production from R1 and R3
    dC_D_dt = F/V * (CDin - C_D) + r3 + r4  # Production from R3 and R4
    dC_E_dt = F/V * (CEin - C_E) + 2*r1 + r2  # Production from R1 and R2
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]