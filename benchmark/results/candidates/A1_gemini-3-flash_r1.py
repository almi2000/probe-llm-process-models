def rhs(t, y, params):
    """
    Computes the time derivatives for a CSTR with reaction A -> B.
    
    Assumptions:
    1. Perfect mixing: Concentration in the exit stream equals concentration inside the tank.
    2. Constant liquid volume (V) and constant density: Inlet flow rate equals outlet flow rate (F).
    3. Isothermal operation: The rate constant k remains constant over time.
    4. First-order kinetics: Reaction rate r = k * CA.
    """
    # Unpack state vector
    CA, CB = y
    
    # Unpack parameters from dictionary
    F = params['F']        # Volumetric flow rate (m^3/s)
    V = params['V']        # Reactor volume (m^3)
    k = params['k']        # First-order rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    # Mass balance for species A: Accumulation = In - Out - Consumption
    # d(V*CA)/dt = F*CAin - F*CA - V*k*CA
    dCAdt = (F / V) * (CAin - CA) - k * CA
    
    # Mass balance for species B: Accumulation = In - Out + Generation
    # d(V*CB)/dt = F*CBin - F*CB + V*k*CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    return [dCAdt, dCBdt]