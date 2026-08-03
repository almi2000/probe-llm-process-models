def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate (m^3/s)
    V = params['V']  # Volume of the reactor (m^3)
    k = params['k']  # Rate constant (1/m^3*s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)

    # Unpack the state vector
    CA, CB = y  # Current concentrations of A and B (mol/m^3)

    # Rate of reaction: r = k * C_A**2 (mol of reaction per m^3 per s)
    r = k * CA**2

    # Material balance equations for species A and B
    dCA_dt = -r + F/V * (CAin - CA)  # Change in concentration of A
    dCB_dt = r + F/V * (CBin - CB)   # Change in concentration of B

    return [dCA_dt, dCB_dt]