def rhs(t, y, params):
    # Unpack parameters and state vector
    F = params['F']  # Volumetric flow rate (m^3/s)
    V = params['V']  # Volume of the reactor (m^3)
    k = params['k']  # Rate constant (1/m^3*s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    CA, CB = y  # Current concentrations of A and B (mol/m^3)
    
    # Reaction rate
    r = k * CA**2  # mol of reaction per m^3 per s
    
    # Material balances
    dCA_dt = -r + F/V * (CAin - CA)  # Rate of change of concentration of A
    dCB_dt = r + F/V * (CBin - CB)   # Rate of change of concentration of B
    
    return [dCA_dt, dCB_dt]