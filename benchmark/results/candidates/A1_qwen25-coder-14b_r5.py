def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate in m^3/s
    V = params['V']  # Volume of the reactor in m^3
    k = params['k']  # Rate constant for the reaction A -> B in 1/s
    CAin = params['CAin']  # Inlet concentration of species A in mol/m^3
    CBin = params['CBin']  # Inlet concentration of species B in mol/m^3
    
    # Unpack the state vector y
    C_A, C_B = y  # Concentrations of species A and B in mol/m^3
    
    # Rate of reaction for species A (irreversible first-order)
    rA = -k * C_A  # Negative sign indicates consumption of A
    
    # Material balance equations
    dCAdt = F/V * (CAin - C_A) + rA  # Change in concentration of A
    dCBdt = F/V * (CBin - C_B) - rA  # Change in concentration of B (production from A)
    
    return [dCAdt, dCBdt]