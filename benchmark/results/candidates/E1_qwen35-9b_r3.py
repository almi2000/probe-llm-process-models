def rhs(t, y, params):
    """
    CSTR species mole balances for isothermal perfectly mixed reactor.
    
    State vector y = [C_A, C_B, C_C, C_D, C_E] (mol/m^3)
    
    Assumptions:
    - Isothermal conditions (T constant, so k values are constant)
    - Constant liquid density (constant volume V)
    - Perfect mixing (concentration uniform throughout reactor)
    - Irreversible reactions with mass-action kinetics as specified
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
    
    CA, CB, CC, CD, CE = y
    
    # Reaction rates (mass-action kinetics)
    r1 = k1 * CB**2  # R1: 2B -> C + 2E
    r2 = k2 * CA     # R2: A -> E
    r3 = k3 * CB     # R3: B -> C + D
    r4 = k4 * CB     # R4: B -> A + D
    
    # Species balances: dCi/dt = (F/V)(C_i,in - C_i) + net_generation
    # Stoichiometric coefficients from reactions:
    # R1: A=0, B=-2, C=+1, D=0, E=+2
    # R2: A=-1, B=0, C=0, D=0, E=+1
    # R3: A=0, B=-1, C=+1, D=+1, E=0
    # R4: A=+1, B=-1, C=0, D=+1, E=0
    
    dCA_dt = (F/V)*(CAin - CA) - r2 + r4
    dCB_dt = (F/V)*(CBin - CB) - 2*r1 - r3 - r4
    dCC_dt = (F/V)*(CCin - CC) + r1 + r3
    dCD_dt = (F/V)*(CDin - CD) + r3 + r4
    dCE_dt = (F/V)*(CEin - CE) + 2*r1 + r2
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]