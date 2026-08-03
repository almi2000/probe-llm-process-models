def rhs(t, y, params):
    """
    Right-hand side for a CSTR dynamic model.
    Assumptions:
    1. Perfect mixing (CSTR).
    2. Constant liquid volume (V) and constant density.
    3. Isothermal operation.
    4. Reaction 2A -> B with rate r = k*CA^2 (mol reaction / m^3 / s).
    """
    # Unpack state vector
    CA, CB = y
    
    # Unpack parameters
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Mass balances: dCi/dt = (F/V)*(Ci_in - Ci) + ri
    # Stoichiometry for 2A -> B: r_A = -2*r, r_B = +1*r
    dCAdt = (F / V) * (CAin - CA) - 2 * k * CA**2
    dCBdt = (F / V) * (CBin - CB) + k * CA**2
    
    return [dCAdt, dCBdt]