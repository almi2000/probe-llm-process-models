def rhs(t, y, params):
    # Unpack parameters and state vector
    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']
    
    # Unpack state vector
    CA1, CB1, CA2, CB2 = y
    
    # Calculate the flow rate into reactor 1 (feed + recycle)
    F_in1 = F0 + R
    
    # Calculate the concentration of A and B entering reactor 1
    CA_in1 = (F0 * CA0 + R * CA2) / F_in1
    CB_in1 = (F0 * CB0 + R * CB2) / F_in1
    
    # Reaction rates in reactors
    rA1 = -k * CA1
    rA2 = -k * CA2
    
    # Material balances for reactor 1
    dCA1_dt = (F_in1 * (CA_in1 - CA1) + V1 * rA1) / V1
    dCB1_dt = (F_in1 * (CB_in1 - CB1) - V1 * rA1) / V1
    
    # Material balances for reactor 2
    F_in2 = F_in1 - R
    CA_in2 = CA1
    CB_in2 = CB1
    dCA2_dt = (F_in2 * (CA_in2 - CA2) + V2 * rA2) / V2
    dCB2_dt = (F_in2 * (CB_in2 - CB2) - V2 * rA2) / V2
    
    # Return the derivatives
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]