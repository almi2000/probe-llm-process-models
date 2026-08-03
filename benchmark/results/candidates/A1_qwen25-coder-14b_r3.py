def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate in m^3/s
    V = params['V']  # Volume of the reactor in m^3
    k = params['k']  # Rate constant for reaction A -> B in 1/s
    CAin = params['CAin']  # Inlet concentration of species A in mol/m^3
    CBin = params['CBin']  # Inlet concentration of species B in mol/m^3
    
    # Unpack the state vector y into concentrations
    C_A, C_B = y
    
    # Mass balance for species A: 
    # Rate of change of moles of A = Inflow rate - Outflow rate - Reaction rate
    dCAdt = (F * CAin - F * C_A - k * C_A * V) / V
    
    # Mass balance for species B:
    # Rate of change of moles of B = Inflow rate - Outflow rate + Reaction rate
    dCBdt = (F * CBin - F * C_B + k * C_A * V) / V
    
    return [dCAdt, dCBdt]