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
    
    # Total volumetric flow into reactor 1: fresh feed + recycle
    F1 = F0 + R  # m^3/s
    # Outlet flow from reactor 1 is F1 (steady-state assumption for CSTRs)
    # Outlet flow from reactor 2: F2 = F1 - R (since recycle is drawn back)
    F2 = F1 - R  # m^3/s
    
    # Reaction rate for A: -k * CA
    # For CSTRs, the material balance for each species is:
    # d(CA)/dt = (F_in * CA_in - F_out * CA_out - V * k * CA) / V
    # But since we're using the steady-state form for ODEs (for solve_ivp), we use:
    # d(CA)/dt = (F_in * CA_in - F_out * CA_out - V * k * CA) / V
    # However, since we're modeling the transient behavior, we use the general form:
    # d(CA)/dt = (F_in * CA_in - F_out * CA_out - V * k * CA) / V
    # But note: for CSTRs in series, we assume perfect mixing and constant volume.
    
    # Reactor 1:
    dCA1dt = (F0 * CA0 + R * CB2 - F1 * CA1 - V1 * k * CA1) / V1
    dCB1dt = (F0 * CB0 + R * CB2 - F1 * CB1 + V1 * k * CA1) / V1
    
    # Reactor 2:
    dCA2dt = (F1 * CA1 - F2 * CA2 - V2 * k * CA2) / V2
    dCB2dt = (F1 * CB1 - F2 * CB2 + V2 * k * CA2) / V2
    
    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]