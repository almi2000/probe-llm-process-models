def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # Volumetric flow rate (m^3/s)
    V = params['V']  # Volume of the reactor (m^3)
    k1 = params['k1']  # Rate constant for reaction A -> B (s^-1)
    k2 = params['k2']  # Rate constant for reaction B -> C (s^-1)
    k3 = params['k3']  # Rate constant for reaction 2A -> D (m^3/mol/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # Inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # Inlet concentration of D (mol/m^3)

    # Unpack the state vector
    CA, CB, CC, CD = y

    # Calculate reaction rates
    r1 = k1 * CA  # Rate for A -> B
    r2 = k2 * CB  # Rate for B -> C
    r3 = k3 * CA**2  # Rate for 2A -> D

    # Material balance equations (assuming steady state and perfect mixing)
    dCA_dt = (F/V) * (CAin - CA) - r1 - 2*r3  # Change in concentration of A
    dCB_dt = (F/V) * (CBin - CB) + r1 - r2  # Change in concentration of B
    dCC_dt = (F/V) * (CCin - CC) + r2  # Change in concentration of C
    dCD_dt = (F/V) * (CDin - CD) + r3  # Change in concentration of D

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]