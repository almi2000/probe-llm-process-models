def rhs(t, y, params):
    """
    CSTR mass balance ODEs for species A and B
    
    State vector: y = [C_A, C_B] (mol/m^3)
    
    Assumptions:
    - Perfect mixing (C_outlet = C_reactor)
    - Constant volume V
    - Isothermal operation
    - Constant liquid density
    - Irreversible reaction 2A -> B
    - Rate r = k*C_A^2 is defined per mole of reaction events
    """
    F, V, k, CAin, CBin = params['F'], params['V'], params['k'], params['CAin'], params['CBin']
    
    CA, CB = y[0], y[1]
    
    # Dilution rate (s^-1)
    dilution = F / V
    
    # Reaction rate (mol/m^3/s per reaction event)
    r = k * CA**2
    
    # Stoichiometry: 2A -> B
    # A consumption: 2*r, B production: 1*r
    
    dCA_dt = dilution * (CAin - CA) - 2 * r
    dCB_dt = dilution * (CBin - CB) + r
    
    return [dCA_dt, dCB_dt]