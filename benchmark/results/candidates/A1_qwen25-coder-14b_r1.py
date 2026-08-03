def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate in m^3/s
    V = params['V']  # Volume of the reactor in m^3
    k = params['k']  # Rate constant for reaction A -> B in 1/s
    CAin = params['CAin']  # Inlet concentration of species A in mol/m^3
    CBin = params['CBin']  # Inlet concentration of species B in mol/m^3
    
    # Unpack the state vector y into concentrations
    CA, CB = y  # Concentration of species A and B in mol/m^3
    
    # Material balance for species A: d(CA)/dt = (F/V)*(CAin - CA) - k*CA
    dCAdt = (F/V)*(CAin - CA) - k*CA
    
    # Material balance for species B: d(CB)/dt = (F/V)*(CBin - CB) + k*CA
    dCBdt = (F/V)*(CBin - CB) + k*CA
    
    # Return the derivatives as a list in the order [dCAdt, dCBdt]
    return [dCAdt, dCBdt]