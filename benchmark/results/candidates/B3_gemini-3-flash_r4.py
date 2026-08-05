def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for a CSTR.
    
    Assumptions:
    1. Perfect mixing (C_A, C_B inside reactor = C_A, C_B in exit stream).
    2. Constant liquid volume (V) and constant density.
    3. Isothermal operation (k is constant).
    4. Reaction stoichiometry 2A -> B implies dCA/dt_rxn = -2*r and dCB/dt_rxn = +r.
    """
    CA, CB = y
    
    # Extract parameters from dict
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Reaction rate: r = k * CA^2 (mol of reaction per m^3 per s)
    r = k * (CA**2)
    
    # Mass balances: Accumulation = In - Out + Generation
    # dCA/dt = (F/V)*(CAin - CA) - 2*r
    # dCB/dt = (F/V)*(CBin - CB) + r
    
    tau_inv = F / V
    dcadt = tau_inv * (CAin - CA) - 2.0 * r
    dcbdt = tau_inv * (CBin - CB) + r
    
    return [dcadt, dcbdt]