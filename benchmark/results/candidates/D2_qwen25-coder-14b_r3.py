def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k1 = params['k1']  # reaction rate constant for A -> B (1/s)
    k2 = params['k2']  # reaction rate constant for B -> C (1/s)
    k3 = params['k3']  # reaction rate constant for 2A -> D (m^3/mol/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # inlet concentration of D (mol/m^3)

    # Unpack the state vector
    CA, CB, CC, CD = y

    # Calculate reaction rates
    r1 = k1 * CA  # rate for A -> B
    r2 = k2 * CB  # rate for B -> C
    r3 = k3 * CA**2  # rate for 2A -> D

    # Material balances (assuming steady state and perfect mixing)
    dCA_dt = (F/V) * (CAin - CA) - r1 - 2*r3  # mass balance for A
    dCB_dt = (F/V) * (CBin - CB) + r1 - r2     # mass balance for B
    dCC_dt = (F/V) * (CCin - CC) + r2          # mass balance for C
    dCD_dt = (F/V) * (CDin - CD) + r3          # mass balance for D

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]