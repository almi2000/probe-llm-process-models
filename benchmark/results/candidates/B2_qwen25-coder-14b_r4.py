def rhs(t, y, params):
    # Unpack state vector and parameters
    CA, CB, V = y
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Assumption: No outflow, so the volume increases with inflow rate
    dVdt = Fin
    
    # Mass balance for species A
    # Rate of change of moles of A = Inflow rate - Reaction rate
    dCA_dt = (Fin * CAin) / V - k * CA  # Concentration changes due to reaction and inflow
    
    # Mass balance for species B
    # Rate of change of moles of B = Outflow rate + Reaction rate
    dCB_dt = (Fin * CBin) / V + k * CA  # Concentration changes due to reaction and inflow
    
    return [dCA_dt, dCB_dt, dVdt]