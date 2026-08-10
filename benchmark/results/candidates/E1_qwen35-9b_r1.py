def rhs(t, y, params):
    """
    RHS function for CSTR mole balances (dC/dt = F/V*(C_in - C) + r).
    
    Assumptions:
    - Isothermal operation (k values constant)
    - Constant liquid density and volume V
    - Perfect mixing (exit concentrations = reactor concentrations)
    - Irreversible reactions with mass-action kinetics
    
    State vector y = [C_A, C_B, C_C, C_D, C_E] (mol/m^3)
    """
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
    
    # Species concentrations from state vector
    C_A, C_B, C_C, C_D, C_E = y
    
    # Reaction rates (mol/m^3/s)
    r1 = k1 * C_B**2      # R1: 2B -> C + 2E
    r2 = k2 * C_A         # R2: A -> E
    r3 = k3 * C_B         # R3: B -> C + D
    r4 = k4 * C_B         # R4: B -> A + D
    
    # Net generation rates from reactions (mol/m^3/s)
    r_A = -r2 + r4        # A consumed by R2, produced by R4
    r_B = -2*r1 - r3 - r4 # B consumed by all reactions (R1 uses 2B)
    r_C = r1 + r3         # C produced by R1 and R3
    r_D = r3 + r4         # D produced by R3 and R4
    r_E = 2*r1 + r2       # E produced by R1 (2E) and R2
    
    # Volumetric flow rate per volume (1/s)
    space_velocity = F / V
    
    # Mole balances: dC/dt = space_velocity*(C_in - C) + r_reaction
    dCA_dt = space_velocity * (CAin - C_A) + r_A
    dCB_dt = space_velocity * (CBin - C_B) + r_B
    dCC_dt = space_velocity * (CCin - C_C) + r_C
    dCD_dt = space_velocity * (CDin - C_D) + r_D
    dCE_dt = space_velocity * (CEin - C_E) + r_E
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]