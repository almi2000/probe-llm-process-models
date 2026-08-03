def rhs(t, y, params):
    # State vector: y = [CA1, CB1, CA2, CB2] in mol/m^3
    CA1, CB1, CA2, CB2 = y
    
    # Extract parameters
    F0 = params['F0']   # m^3/s
    R = params['R']     # m^3/s
    V1 = params['V1']   # m^3
    V2 = params['V2']   # m^3
    k = params['k']     # 1/s
    CA0 = params['CA0'] # mol/m^3
    CB0 = params['CB0'] # mol/m^3
    
    # Assumptions:
    # - Constant liquid density => volumetric flow rates are mass-conserving
    # - Perfect mixing and isothermal operation
    # - Reaction: A -> B, first-order, irreversible, rate = k * CA
    # - Recycle stream R is drawn from reactor 2 outlet and returned to mixer before reactor 1
    # - Fresh feed F0 enters mixer, mixed with recycle R to form inlet to reactor 1
    # - Outlet from reactor 1 goes to reactor 2
    # - No other reactions or species
    
    # Inlet to reactor 1: fresh feed + recycle
    F_in1 = F0 + R
    CA_in1 = (F0 * CA0 + R * CB2) / F_in1  # Recycle stream contains B from reactor 2
    CB_in1 = (F0 * CB0 + R * CB2) / F_in1
    
    # Reactor 1: mass balance for A and B
    dCA1dt = (F_in1 * CA_in1 - F_in1 * CA1 - k * V1 * CA1) / V1
    dCB1dt = (F_in1 * CB_in1 - F_in1 * CB1 + k * V1 * CA1) / V1
    
    # Inlet to reactor 2: outlet from reactor 1
    CA_in2 = CA1
    CB_in2 = CB1
    
    # Reactor 2: mass balance for A and B
    dCA2dt = (F_in1 * CA_in2 - F_in1 * CA2 - k * V2 * CA2) / V2
    dCB2dt = (F_in1 * CB_in2 - F_in1 * CB2 + k * V2 * CA2) / V2
    
    # Return derivatives
    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]