def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate in m^3/s
    V = params['V']  # Volume of the reactor in m^3
    k = params['k']  # Rate constant for the reaction A -> B in 1/s
    CAin = params['CAin']  # Inlet concentration of species A in mol/m^3
    CBin = params['CBin']  # Inlet concentration of species B in mol/m^3
    
    # Unpack state vector y into concentrations
    C_A, C_B = y
    
    # Assumptions:
    # - The reactor is perfectly mixed and operates at constant volume V.
    # - The reaction A -> B is irreversible and first-order.
    # - The liquid density is constant.
    
    # Rate of change of concentration of species A
    dCAdt = (F / V) * (CAin - C_A) - k * C_A
    
    # Rate of change of concentration of species B
    dCBdt = (F / V) * (CBin - C_B) + k * C_A
    
    return [dCAdt, dCBdt]