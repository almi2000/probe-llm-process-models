def rhs(t, y, params):
    # Unpack state vector and parameters
    CA, CB, V = y
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Assumption: Liquid density is constant, so volume increase is solely due to inflow.
    dVdt = Fin  # Volume derivative is the feed flow rate
    
    # Mass balance for species A
    # Rate of change of mass of A = Inflow rate - Outflow rate - Reaction rate
    # Since there's no outflow, outflow rate is zero.
    # Reaction rate = k * CA (first-order reaction)
    dCA_dt = Fin * CAin - k * CA
    
    # Mass balance for species B
    # Rate of change of mass of B = Inflow rate + Reaction rate
    # Since there's no outflow, outflow rate is zero.
    # Reaction rate = k * CA (first-order reaction)
    dCB_dt = Fin * CBin + k * CA
    
    return [dCA_dt, dCB_dt, dVdt]