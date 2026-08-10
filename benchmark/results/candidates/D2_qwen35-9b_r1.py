def rhs(t, y, params):
    """
    RHS function for Van de Vusse CSTR model
    
    State vector y = [CA, CB, CC, CD] (mol/m³)
    
    Assumptions:
    - Isothermal operation (k values constant)
    - Constant liquid density (F constant)
    - Perfect mixing (CSTR)
    - Irreversible reactions
    - Single phase liquid system
    
    Parameters from dict with keys: F, V, k1, k2, k3, CAin, CBin, CCin, CDin
    """
    # Unpack state variables
    CA = y[0]
    CB = y[1]
    CC = y[2]
    CD = y[3]
    
    # Unpack parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    
    # Reaction rates (mol/(m³·s))
    r1 = k1 * CA
    r2 = k2 * CB
    r3 = k3 * CA**2
    
    # Stoichiometric coefficients:
    # A -> B (r1): A consumed (-1), B produced (+1)
    # B -> C (r2): B consumed (-1), C produced (+1)
    # 2A -> D (r3): A consumed (-2), D produced (+1)
    
    # Mass balance equations: dC/dt = (F/V)*(Cin - C) + reaction_rate_contribution
    dCA_dt = (F/V) * (CAin - CA) - r1 - 2*r3
    dCB_dt = (F/V) * (CBin - CB) + r1 - r2
    dCC_dt = (F/V) * (CCin - CC) + r2
    dCD_dt = (F/V) * (CDin - CD) + r3
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]