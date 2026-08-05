def rhs(t, y, params):
    # Inertial effects neglected due to constant liquid volume V.
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # constant liquid volume (m^3)

    # Concentrations of species A, B, C and D
    CA = y[0]  # mol/m^3
    CB = y[1]  # mol/m^3
    CC = y[2]  # mol/m^3
    CD = y[3]  # mol/m^3

    k1 = params['k1']  # rate constant for A -> B reaction (s^-1)
    k2 = params['k2']  # rate constant for B -> C reaction (s^-1)
    k3 = params['k3']  # rate constant for 2A -> D reaction (m^3/s)

    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # inlet concentration of D (mol/m^3)

    dCAdt = -k1 * CA + k2 * CB - k3 * CA**2 * F / V  # rate of change of A
    dBdt = k1 * CA - k2 * CB + CDin * F / V  # rate of change of B
    dCBdt = k2 * CB - k3 * CDin * F / V  # rate of change of C
    dCDdt = k3 * CA**2 * F / V  # rate of change of D

    return [dCAdt, dBdt, dCBdt, dCDdt]