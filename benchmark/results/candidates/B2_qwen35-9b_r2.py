def rhs(t, y, params):
    """
    Semi-batch stirred reactor ODE RHS for scipy.integrate.solve_ivp.
    
    State vector y = [CA, CB, V] (mol/m³, mol/m³, m³)
    Reaction: A -> B (first-order irreversible, rate = k*CA)
    
    Assumptions:
    - Perfectly mixed reactor (uniform composition throughout)
    - Isothermal operation (k constant)
    - Constant liquid density (volume changes only due to feed)
    - No outflow (semi-batch mode)
    - Feed concentrations CAin and CBin are constant
    """
    Fin = params['Fin']   # Volumetric feed flow rate (m³/s)
    k = params['k']       # First-order rate constant (1/s)
    CAin = params['CAin'] # Inlet concentration of A (mol/m³)
    CBin = params['CBin'] # Inlet concentration of B (mol/m³)
    
    CA, CB, V = y[0], y[1], y[2]
    
    # Volume balance: dV/dt = Fin (no outflow)
    dVdt = Fin
    
    # Species A balance: accumulation = in - reaction
    # d(CA*V)/dt = Fin*CAin - k*CA*V
    # CA*dV/dt + V*dCA/dt = Fin*CAin - k*CA*V
    # dCA/dt = (Fin*(CAin - CA) - k*CA*V) / V
    dCAdt = (Fin * (CAin - CA) - k * CA * V) / V
    
    # Species B balance: accumulation = in + reaction (A->B produces B)
    # d(CB*V)/dt = Fin*CBin + k*CA*V
    # CB*dV/dt + V*dCB/dt = Fin*CBin + k*CA*V
    # dCB/dt = (Fin*(CBin - CB) + k*CA*V) / V
    dCBdt = (Fin * (CBin - CB) + k * CA * V) / V
    
    return [dCAdt, dCBdt, dVdt]