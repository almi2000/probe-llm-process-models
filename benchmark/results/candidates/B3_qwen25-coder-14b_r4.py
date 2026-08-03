def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate (m^3/s)
    V = params['V']  # Volume of the reactor (m^3)
    k = params['k']  # Rate constant (1/(mol/m^3)^2 * s^-1)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)

    # Unpack the state vector
    CA, CB = y

    # Calculate the rate of reaction
    r = k * CA**2  # Rate of reaction (mol of reaction per m^3 per s)

    # Material balance equations
    dCA_dt = -r + F/V * (CAin - CA)  # Change in concentration of A
    dCB_dt = r + F/V * (CBin - CB)   # Change in concentration of B

    return [dCA_dt, dCB_dt]