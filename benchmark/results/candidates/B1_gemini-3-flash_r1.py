def rhs(t, y, params):
    """
    Computes the derivatives for a CSTR with an irreversible first-order reaction A -> B.
    
    Assumptions:
    1. Perfectly mixed reactor (CSTR).
    2. Constant liquid volume (V) and constant density (rho), implying F_in = F_out = F.
    3. Constant heat capacity (Cp) and heat of reaction (dHr).
    4. Arrhenius kinetics for the first-order reaction rate: r = k(T) * CA.
    5. Negligible shaft work and potential/kinetic energy changes in the energy balance.
    """
    # Unpack state vector
    CA, CB, T = y
    
    # Unpack parameters
    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Arrhenius rate constant
    k = k0 * (2.718281828459045 ** (-Ea / (R * T)))
    
    # Reaction rate per unit volume
    r = k * CA
    
    # Mass balance for A: dCA/dt = (F/V)*(CAin - CA) - r
    dCAdt = (F / V) * (CAin - CA) - r
    
    # Mass balance for B: dCB/dt = (F/V)*(CBin - CB) + r
    dCBdt = (F / V) * (CBin - CB) + r
    
    # Energy balance: 
    # rho*V*Cp*dT/dt = rho*F*Cp*(Tin - T) + (-dHr)*V*r - UA*(T - Tc)
    # Note: dHr is negative for exothermic reactions, so -dHr is the heat released.
    dTdt = (F / V) * (Tin - T) + (-dHr * r) / (rho * Cp) - (UA * (T - Tc)) / (rho * V * Cp)
    
    return [dCAdt, dCBdt, dTdt]