def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D] in mol/m^3
    C_A, C_B, C_C, C_D = y
    
    # Extract parameters
    F = params['F']  # volumetric flow rate, m^3/s
    V = params['V']  # reactor volume, m^3
    k1 = params['k1']  # rate constant for A -> B, s^-1
    k2 = params['k2']  # rate constant for B -> C, s^-1
    k3 = params['k3']  # rate constant for 2A -> D, m^3/mol/s
    CAin = params['CAin']  # inlet concentration of A, mol/m^3
    CBin = params['CBin']  # inlet concentration of B, mol/m^3
    CCin = params['CCin']  # inlet concentration of C, mol/m^3
    CDin = params['CDin']  # inlet concentration of D, mol/m^3
    
    # Reaction rates (mol/m^3/s)
    r1 = k1 * C_A  # A -> B
    r2 = k2 * C_B  # B -> C
    r3 = k3 * C_A**2  # 2A -> D
    
    # Material balances (isothermal, perfectly mixed CSTR)
    # dC_A/dt = (F/V)*(CAin - C_A) - r1 + r3  # note: r3 consumes 2A, so -2*r3 for A
    # dC_B/dt = (F/V)*(CBin - C_B) + r1 - r2
    # dC_C/dt = (F/V)*(CCin - C_C) + r2
    # dC_D/dt = (F/V)*(CDin - C_D) + r3
    
    # Corrected for stoichiometry: r3 consumes 2 moles of A per mole of D
    dC_Adt = (F/V)*(CAin - C_A) - r1 - 2*r3
    dC_Bdt = (F/V)*(CBin - C_B) + r1 - r2
    dC_Cdt = (F/V)*(CCin - C_C) + r2
    dC_Ddt = (F/V)*(CDin - C_D) + r3
    
    return [dC_Adt, dC_Bdt, dC_Cdt, dC_Ddt]