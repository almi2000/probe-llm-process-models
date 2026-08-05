def rhs(t, y, params):
    """
    Computes the time derivatives for concentrations in an isothermal CSTR.
    
    Assumptions:
    1. Constant liquid volume (V) and density: dV/dt = 0.
    2. Perfectly mixed: Concentration in the reactor equals the exit concentration.
    3. Isothermal operation: Reaction rate constant k remains constant.
    4. First-order irreversible reaction A -> B: Rate = k * CA.
    """
    # Unpack state vector
    CA, CB = y
    
    # Unpack parameters from dict
    F = params['F']        # Volumetric flow rate (m^3/s)
    V = params['V']        # Reactor volume (m^3)
    k = params['k']        # Rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    # Mass balance for species A: Accumulation = In - Out - Consumption
    # d(V*CA)/dt = F*CAin - F*CA - V*k*CA
    dCAdt = (F / V) * (CAin - CA) - k * CA
    
    # Mass balance for species B: Accumulation = In - Out + Generation
    # d(V*CB)/dt = F*CBin - F*CB + V*k*CA
    dCBdt = (F / V) * (CBin - CB) + k * CA
    
    return [dCAdt, dCBdt]