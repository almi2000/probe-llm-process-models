def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k1 = params['k1']  # rate constant for A -> B (1/s)
    k2 = params['k2']  # rate constant for B -> C (1/s)
    k3 = params['k3']  # rate constant for 2A -> D (m^3/mol/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # inlet concentration of D (mol/m^3)

    # Unpack state vector y
    CA, CB, CC, CD = y

    # Calculate reaction rates
    r1 = k1 * CA  # A -> B
    r2 = k2 * CB  # B -> C
    r3 = k3 * CA**2  # 2A -> D

    # Material balance equations for each species
    dCA_dt = (F / V) * (CAin - CA) - r1 - 2 * r3  # Consumption of A in reaction 2A -> D is twice as fast
    dCB_dt = (F / V) * (CBin - CB) + r1 - r2  # Formation of B from A and consumption in reaction B -> C
    dCC_dt = (F / V) * (CCin - CC) + r2  # Formation of C from B
    dCD_dt = (F / V) * (CDin - CD) + r3  # Formation of D from 2A

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]