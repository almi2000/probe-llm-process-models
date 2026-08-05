def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D] in mol/m^3
    C_A, C_B, C_C, C_D = y
    
    # Extract parameters
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k1 = params['k1']  # 1/s
    k2 = params['k2']  # 1/s
    k3 = params['k3']  # 1/(mol/m^3)/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    CCin = params['CCin']  # mol/m^3
    CDin = params['CDin']  # mol/m^3
    
    # Reaction rates (irreversible)
    r1 = k1 * C_A  # A -> B
    r2 = k2 * C_B  # B -> C
    r3 = k3 * C_A**2  # 2A -> D
    
    # Material balances for each species (isothermal, perfectly mixed, constant volume)
    # dC_A/dt = (F/V)*(CAin - C_A) - r1 + 2*r3  # Note: 2*r3 because 2A are consumed per D formed
    # dC_B/dt = (F/V)*(CBin - C_B) + r1 - r2
    # dC_C/dt = (F/V)*(CCin - C_C) + r2
    # dC_D/dt = (F/V)*(CDin - C_D) + r3
    
    # Since the reactor is perfectly mixed and isothermal with constant volume, the material balance for each species is:
    # dC_i/dt = (F/V)*(C_in - C_i) - r_i (with appropriate stoichiometric coefficients)
    
    dC_A_dt = (F/V) * (CAin - C_A) - r1 + 2*r3  # 2*r3 because 2 moles of A are consumed per mole of D formed
    dC_B_dt = (F/V) * (CBin - C_B) + r1 - r2
    dC_C_dt = (F/V) * (CCin - C_C) + r2
    dC_D_dt = (F/V) * (CDin - C_D) + r3
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt]