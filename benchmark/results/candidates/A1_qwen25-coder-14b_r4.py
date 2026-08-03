def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # volumetric flow rate in m^3/s
    V = params['V']  # reactor volume in m^3
    k = params['k']  # reaction rate constant in 1/s
    CAin = params['CAin']  # inlet concentration of A in mol/m^3
    CBin = params['CBin']  # inlet concentration of B in mol/m^3
    
    # Unpack the state vector y
    CA, CB = y  # current concentrations of A and B in mol/m^3
    
    # Material balance equations for species A and B
    dCA_dt = (F/V) * (CAin - CA) - k * CA  # rate of change of concentration of A
    dCB_dt = (F/V) * (CBin - CB) + k * CA   # rate of change of concentration of B
    
    return [dCA_dt, dCB_dt]