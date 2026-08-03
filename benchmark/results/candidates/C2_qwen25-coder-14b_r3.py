def rhs(t, y, params):
    # Unpack parameters
    F0 = params['F0']  # Feed volumetric flow rate (m^3/s)
    R = params['R']    # Recycle stream volumetric flow rate (m^3/s)
    V1 = params['V1']  # Volume of reactor 1 (m^3)
    V2 = params['V2']  # Volume of reactor 2 (m^3)
    k = params['k']    # Rate constant for reaction A -> B (1/s)
    CA0 = params['CA0']  # Inlet concentration of species A in feed (mol/m^3)
    CB0 = params['CB0']  # Inlet concentration of species B in feed (mol/m^3)

    # Unpack state vector
    CA1, CB1, CA2, CB2 = y

    # Calculate the flow rate into reactor 1 (feed + recycle)
    F1 = F0 + R

    # Material balance for reactor 1
    dCA1_dt = (F0 * CA0 - CA1 * F1) / V1 - k * CA1
    dCB1_dt = (F0 * CB0 + CA1 * k - CB1 * F1) / V1

    # Material balance for reactor 2
    dCA2_dt = (CA1 * F1 - CA2 * F1) / V2 - k * CA2
    dCB2_dt = (CB1 * F1 + CA2 * k - CB2 * F1) / V2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]