def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate (m^3/s)
    V = params['V']  # Volume of the reactor (m^3)
    k = params['k']  # Rate constant (1/(mol/m^3)^2/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)

    # Unpack state vector
    CA, CB = y  # Current concentrations of A and B (mol/m^3)

    # Calculate the rate of reaction
    r = k * CA**2  # Reaction rate (mol of reaction per m^3 per s)

    # Material balance equations for species A and B
    dCA_dt = F/V * (CAin - CA) - r  # Rate of change of concentration of A
    dCB_dt = F/V * (CBin - CB) + r   # Rate of change of concentration of B

    return [dCA_dt, dCB_dt]