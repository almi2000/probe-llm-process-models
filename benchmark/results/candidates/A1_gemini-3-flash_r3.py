def rhs(t, y, params):
    """
    Computes the time derivatives for a CSTR with reaction A -> B.
    
    Assumptions:
    1. Perfect mixing (concentration inside reactor equals outlet concentration).
    2. Constant liquid volume (V) and constant density.
    3. Isothermal operation (k is constant).
    4. First-order irreversible reaction rate: r = k * CA.
    5. Stoichiometry is 1:1 (one mole of A consumed produces one mole of B).
    """
    # Unpack state vector
    CA, CB = y
    
    # Unpack parameters from dictionary
    F = params['F']        # Volumetric flow rate (m^3/s)
    V = params['V']        # Reactor volume (m^3)
    k = params['k']        # Reaction rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    # Mass balance for Species A: Accumulation = In - Out - Reaction
    # d(V*CA)/dt = F*CAin - F*CA - V*k*CA
    dCAdt = (F / V) * (CAin - CA) - k * CA
    
    # Mass balance for Species B: Accumulation = In - Out + Reaction
    # d(V*CB)/dt = F*CBin - F*CB + V*k*CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    return [dCAdt, dCBdt]