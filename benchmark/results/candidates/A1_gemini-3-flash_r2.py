def rhs(t, y, params):
    """
    Computes the time derivatives for a CSTR with an irreversible A -> B reaction.
    
    Assumptions:
    1. Perfectly mixed reactor (CSTR).
    2. Constant liquid volume (V) and constant density.
    3. Isothermal operation (rate constant k is constant).
    4. First-order reaction kinetics: r = k * CA.
    5. Stoichiometry: 1 mole of A consumed produces 1 mole of B.
    """
    # Unpack state vector
    CA, CB = y
    
    # Unpack parameters
    F = params['F']        # Volumetric flow rate (m^3/s)
    V = params['V']        # Reactor volume (m^3)
    k = params['k']        # First-order rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    # Mass balance for Species A: Accumulation = In - Out + Generation
    # V*dCA/dt = F*CAin - F*CA - V*k*CA
    dCAdt = (F / V) * (CAin - CA) - k * CA
    
    # Mass balance for Species B: Accumulation = In - Out + Generation
    # V*dCB/dt = F*CBin - F*CB + V*k*CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    return [dCAdt, dCBdt]