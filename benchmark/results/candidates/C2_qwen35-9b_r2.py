def rhs(t, y, params):
    """
    ODE right-hand side for two CSTRs in series with recycle.
    
    State vector y = [CA1, CB1, CA2, CB2] (mol/m^3)
    Reactor 1 then Reactor 2
    
    Assumptions:
    - Perfectly mixed, isothermal CSTRs
    - Constant liquid density and volume
    - Irreversible first-order reaction A -> B with rate constant k
    - Steady flow rates (F0 + R) through both reactors
    - Mixing point concentrations are weighted averages of fresh feed and recycle
    """
    F0 = params['F0']      # Fresh feed volumetric flow rate (m^3/s)
    R = params['R']        # Recycle volumetric flow rate (m^3/s)
    V1 = params['V1']      # Reactor 1 volume (m^3)
    V2 = params['V2']      # Reactor 2 volume (m^3)
    k = params['k']        # Reaction rate constant (1/s)
    CA0 = params['CA0']    # Fresh feed concentration of A (mol/m^3)
    CB0 = params['CB0']    # Fresh feed concentration of B (mol/m^3)
    
    # Total flow rate through reactors (constant due to constant density)
    F_mix = F0 + R
    
    # Unpack state vector
    CA1, CB1, CA2, CB2 = y
    
    # Material balance for Reactor 1 - Species A
    # V1 * d(CA1)/dt = F_mix * CA_in - F_mix * CA1 - V1 * k * CA1
    # where CA_in = (F0*CA0 + R*CA2) / F_mix
    d_CA1_dt = (F0 * CA0 + R * CA2) / V1 - ((F_mix / V1) + k) * CA1
    
    # Material balance for Reactor 1 - Species B
    # V1 * d(CB1)/dt = F_mix * CB_in - F_mix * CB1 + V1 * k * CA1
    # where CB_in = (F0*CB0 + R*CB2) / F_mix
    d_CB1_dt = (F0 * CB0 + R * CB2) / V1 - (F_mix / V1) * CB1 + k * CA1
    
    # Material balance for Reactor 2 - Species A
    # V2 * d(CA2)/dt = F_mix * CA1 - F_mix * CA2 - V2 * k * CA2
    d_CA2_dt = (F_mix / V2) * CA1 - ((F_mix / V2) + k) * CA2
    
    # Material balance for Reactor 2 - Species B
    # V2 * d(CB2)/dt = F_mix * CB1 - F_mix * CB2 + V2 * k * CA2
    d_CB2_dt = (F_mix / V2) * CB1 - (F_mix / V2) * CB2 + k * CA2
    
    return [d_CA1_dt, d_CB1_dt, d_CA2_dt, d_CB2_dt]