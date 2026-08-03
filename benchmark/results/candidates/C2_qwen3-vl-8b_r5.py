def rhs(t, y, params):
    # State vector: y = [CA1, CB1, CA2, CB2] in mol/m^3
    CA1, CB1, CA2, CB2 = y
    
    # Extract parameters
    F0 = params['F0']      # m^3/s
    R = params['R']        # m^3/s
    V1 = params['V1']      # m^3
    V2 = params['V2']      # m^3
    k = params['k']        # 1/s
    CA0 = params['CA0']    # mol/m^3
    CB0 = params['CB0']    # mol/m^3
    
    # Assume constant density => volumetric flow rates are additive in mixing point
    # Total inlet flow to reactor 1: F0 + R (recycle returned to mixing point)
    F1_in = F0 + R
    F2_in = F1_in  # Reactor 2 inlet flow = reactor 1 outlet flow (no accumulation in piping)
    
    # For reactor 1:
    # d(CA1)/dt = (F1_in * CA0 + R * CA2 - F1_in * CA1 - k * V1 * CA1) / V1
    # d(CB1)/dt = (F1_in * CB0 + R * CB2 - F1_in * CB1 + k * V1 * CA1) / V1
    dCA1dt = (F1_in * CA0 + R * CA2 - F1_in * CA1 - k * V1 * CA1) / V1
    dCB1dt = (F1_in * CB0 + R * CB2 - F1_in * CB1 + k * V1 * CA1) / V1
    
    # For reactor 2:
    # d(CA2)/dt = (F1_in * CA1 - F1_in * CA2 - k * V2 * CA2) / V2
    # d(CB2)/dt = (F1_in * CB1 - F1_in * CB2 + k * V2 * CA2) / V2
    dCA2dt = (F1_in * CA1 - F1_in * CA2 - k * V2 * CA2) / V2
    dCB2dt = (F1_in * CB1 - F1_in * CB2 + k * V2 * CA2) / V2
    
    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]