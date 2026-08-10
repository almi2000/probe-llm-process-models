def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D, C_E] in mol/m^3
    C_A, C_B, C_C, C_D, C_E = y
    
    # Extract parameters
    F = params['F']  # volumetric flow rate, m^3/s
    V = params['V']  # reactor volume, m^3
    k1 = params['k1']  # rate constant for R1, s^-1
    k2 = params['k2']  # rate constant for R2, s^-1
    k3 = params['k3']  # rate constant for R3, s^-1
    k4 = params['k4']  # rate constant for R4, s^-1
    CAin = params['CAin']  # inlet concentration of A, mol/m^3
    CBin = params['CBin']  # inlet concentration of B, mol/m^3
    CCin = params['CCin']  # inlet concentration of C, mol/m^3
    CDin = params['CDin']  # inlet concentration of D, mol/m^3
    CEin = params['CEin']  # inlet concentration of E, mol/m^3
    
    # Reaction rates (mass-action kinetics, irreversible)
    r1 = k1 * C_B**2  # R1: 2B -> C + 2E
    r2 = k2 * C_A     # R2: A -> E
    r3 = k3 * C_B     # R3: B -> C + D
    r4 = k4 * C_B     # R4: B -> A + D
    
    # Mole balances for each species (accumulation = inflow - outflow + net generation)
    # For isothermal, perfectly mixed CSTR with constant volume and constant density:
    # dC_i/dt = (F/V) * (C_i,in - C_i) + (net generation rate of i)
    
    # Species A:
    # Inflow: F * CAin
    # Outflow: F * C_A
    # Net generation: -r2 + r4  (R2 consumes A, R4 produces A)
    dC_A_dt = (F/V) * (CAin - C_A) + (-r2 + r4)
    
    # Species B:
    # Inflow: F * CBin
    # Outflow: F * C_B
    # Net generation: -2*r1 - r2 + r3 - r4  (R1 consumes 2B, R2 consumes 1B, R3 produces 1B, R4 produces 1B)
    dC_B_dt = (F/V) * (CBin - C_B) + (-2*r1 - r2 + r3 - r4)
    
    # Species C:
    # Inflow: F * CCin
    # Outflow: F * C_C
    # Net generation: r1 + r3  (R1 produces 1C, R3 produces 1C)
    dC_C_dt = (F/V) * (CCin - C_C) + (r1 + r3)
    
    # Species D:
    # Inflow: F * CDin
    # Outflow: F * C_D
    # Net generation: r3 + r4  (R3 produces 1D, R4 produces 1D)
    dC_D_dt = (F/V) * (CDin - C_D) + (r3 + r4)
    
    # Species E:
    # Inflow: F * CEin
    # Outflow: F * C_E
    # Net generation: r1 + r2  (R1 produces 2E, R2 produces 1E)
    dC_E_dt = (F/V) * (CEin - C_E) + (r1 + r2)
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]