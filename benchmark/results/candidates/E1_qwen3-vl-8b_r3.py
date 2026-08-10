def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D, C_E] in mol/m^3
    C_A, C_B, C_C, C_D, C_E = y
    F = params['F']  # volumetric flow rate, m^3/s
    V = params['V']  # reactor volume, m^3
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']
    
    # Reaction rate laws (mass-action kinetics, irreversible)
    r1 = k1 * C_B**2
    r2 = k2 * C_A
    r3 = k3 * C_B
    r4 = k4 * C_B
    
    # Mole balances for each species (accumulation = inflow - outflow + net generation)
    # For isothermal, perfectly mixed CSTR with constant volume and constant density:
    # dC_i/dt = (F/V) * (C_in,i - C_i) + (net generation rate of i)
    
    # Species A: consumed in R2, produced in R4
    dC_A_dt = (F/V) * (CAin - C_A) - r2 + r4
    
    # Species B: consumed in R1 (2B), R2 (1B), R3 (1B), R4 (1B); produced in R1 (1B), R3 (1B), R4 (1B)
    # Net consumption: 2*r1 + r2 + r3 + r4 - r1 - r3 - r4 = r1 + r2
    dC_B_dt = (F/V) * (CBin - C_B) - r1 - r2 - r3 + r4
    
    # Species C: produced in R1 (1C), R3 (1C); consumed in none
    dC_C_dt = (F/V) * (CCin - C_C) + r1 + r3
    
    # Species D: produced in R3 (1D), R4 (1D); consumed in none
    dC_D_dt = (F/V) * (CDin - C_D) + r3 + r4
    
    # Species E: produced in R1 (2E), R2 (1E); consumed in none
    dC_E_dt = (F/V) * (CEin - C_E) + 2*r1 + r2
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]