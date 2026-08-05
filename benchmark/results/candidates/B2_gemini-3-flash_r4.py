def rhs(t, y, params):
    """
    Right-hand side for the ODE system of a semi-batch reactor.
    
    Assumptions:
    1. Perfect mixing: Concentrations are uniform throughout the reactor.
    2. Isothermal operation: The rate constant k remains constant.
    3. Constant density: Total volume change is solely due to the inlet flow rate.
    4. Ideal mixing: No volume change upon mixing.
    5. Reaction stoichiometry: A -> B (1:1 molar ratio).
    """
    # Unpack state vector
    CA, CB, V = y
    
    # Unpack parameters
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume balance: dV/dt = Fin - Fout; Fout = 0
    dVdt = Fin
    
    # Species A mole balance: d(V*CA)/dt = Fin*CAin - k*CA*V
    # Using product rule: V*(dCA/dt) + CA*(dV/dt) = Fin*CAin - k*CA*V
    # dCA/dt = (Fin*CAin - k*CA*V - CA*Fin) / V
    dCAdt = (Fin * (CAin - CA) / V) - k * CA
    
    # Species B mole balance: d(V*CB)/dt = Fin*CBin + k*CA*V
    # Using product rule: V*(dCB/dt) + CB*(dV/dt) = Fin*CBin + k*CA*V
    # dCB/dt = (Fin*CBin + k*CA*V - CB*Fin) / V
    dCBdt = (Fin * (CBin - CB) / V) + k * CA
    
    return [dCAdt, dCBdt, dVdt]