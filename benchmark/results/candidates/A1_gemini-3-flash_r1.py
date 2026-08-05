def rhs(t, y, params):
    """
    Calculates the time derivatives for a CSTR with an irreversible first-order reaction A -> B.
    
    Assumptions:
    1. Perfectly mixed reactor (CSTR).
    2. Constant liquid volume (V) and constant fluid density.
    3. Isothermal operation (k is constant).
    4. Reaction rate is first-order with respect to A: r = k * CA.
    """
    # Unpack state vector y = [CA, CB]
    CA, CB = y
    
    # Unpack parameters from dict
    F = params['F']        # Volumetric flow rate (m^3/s)
    V = params['V']        # Reactor volume (m^3)
    k = params['k']        # Rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    # Mass balance for Species A: Accumulation = Flow In - Flow Out - Reaction
    # d(V*CA)/dt = F*CAin - F*CA - V*k*CA
    # Since V is constant: dCA/dt = (F/V)*(CAin - CA) - k*CA
    dCAdt = (F / V) * (CAin - CA) - k * CA
    
    # Mass balance for Species B: Accumulation = Flow In - Flow Out + Generation
    # d(V*CB)/dt = F*CBin - F*CB + V*k*CA
    # Since V is constant: dCB/dt = (F/V)*(CBin - CB) + k*CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    return [dCAdt, dCBdt]