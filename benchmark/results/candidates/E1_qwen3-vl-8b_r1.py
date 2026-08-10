def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D, C_E] in mol/m^3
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
    # For each species, account for stoichiometric coefficients
    
    # Species A:
    # Inflow: F * CAin
    # Outflow: F * C_A
    # Generation: -r2 (from R2) + r4 (from R4)
    dC_A_dt = (F * CAin - F * C_A) / V + (-r2 + r4)
    
    # Species B:
    # Inflow: F * CBin
    # Outflow: F * C_B
    # Generation: -2*r1 (consumed in R1) - r2 (consumed in R2) - r3 (consumed in R3) + r4 (produced in R4)
    dC_B_dt = (F * CBin - F * C_B) / V + (-2*r1 - r2 - r3 + r4)
    
    # Species C:
    # Inflow: F * CCin
    # Outflow: F * C_C
    # Generation: +r1 (produced in R1) + r3 (produced in R3)
    dC_C_dt = (F * CCin - F * C_C) / V + (r1 + r3)
    
    # Species D:
    # Inflow: F * CDin
    # Outflow: F * C_D
    # Generation: +r3 (produced in R3)
    dC_D_dt = (F * CDin - F * C_D) / V + r3
    
    # Species E:
    # Inflow: F * CEin
    # Outflow: F * C_E
    # Generation: +r1 (produced in R1) + r2 (produced in R2)
    dC_E_dt = (F * CEin - F * C_E) / V + (r1 + r2)
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]