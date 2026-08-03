def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F0 = params['F0']  # Feed flow rate (m^3/s)
    R = params['R']    # Recycle flow rate (m^3/s)
    V1 = params['V1']  # Volume of reactor 1 (m^3)
    V2 = params['V2']  # Volume of reactor 2 (m^3)
    k = params['k']    # Rate constant for reaction A -> B (1/s)
    CA0 = params['CA0']  # Inlet concentration of A in feed (mol/m^3)
    CB0 = params['CB0']  # Inlet concentration of B in feed (mol/m^3)

    # Unpack state vector y
    CA1, CB1, CA2, CB2 = y

    # Calculate the flow rate into reactor 1
    F1_in = F0 + R  # Feed plus recycle to reactor 1

    # Calculate the concentration of A and B entering reactor 1
    CA1_in = (F0 * CA0 + R * CA2) / F1_in
    CB1_in = (F0 * CB0 + R * CB2) / F1_in

    # Material balances for reactor 1
    dCA1_dt = -k * V1 * CA1 / F1_in
    dCB1_dt = k * V1 * CA1 / F1_in

    # Material balances for reactor 2
    dCA2_dt = -k * V2 * (CA1_in + dCA1_dt * F1_in / V1) / (F1_in - R)
    dCB2_dt = k * V2 * (CA1_in + dCA1_dt * F1_in / V1) / (F1_in - R)

    # Return the derivatives as a list
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]