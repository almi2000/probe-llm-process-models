def rhs(t, y, params):
    """
    Time derivatives for a semi-batch reactor with reaction A -> B.
    
    Assumptions:
    1. Perfectly mixed (C_i is uniform throughout volume V).
    2. Isothermal operation (k is constant).
    3. Constant liquid density (dV/dt = Fin - Fout).
    4. No outflow (Fout = 0).
    5. First-order kinetics: r = k * CA.
    6. Mass balance for species i: d(Ci*V)/dt = Fin*Ci_in - Fout*Ci + ri*V.
    """
    CA, CB, V = y
    
    # Extract parameters from dict
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume derivative: dV/dt = Fin
    dV_dt = Fin
    
    # Species A balance: V*dCA/dt + CA*dV/dt = Fin*CAin - k*CA*V
    # dCA/dt = (Fin/V)*(CAin - CA) - k*CA
    dCA_dt = (Fin * (CAin - CA) / V) - k * CA
    
    # Species B balance: V*dCB/dt + CB*dV/dt = Fin*CBin + k*CA*V
    # dCB/dt = (Fin/V)*(CBin - CB) + k*CA
    dCB_dt = (Fin * (CBin - CB) / V) + k * CA
    
    return [dCA_dt, dCB_dt, dV_dt]