def rhs(t, y, params):
    """
    RHS function for two CSTRs in series with recycle from reactor 2 to mixing point before reactor 1.
    
    State vector y = [CA1, CB1, CA2, CB2] (mol/m³)
    Reaction: A -> B (first order, rate constant k) in both reactors
    
    Assumptions:
    - Constant liquid density (constant volumetric flow rates throughout)
    - Isothermal operation (k is constant)
    - Perfectly mixed CSTRs
    - No volume change on reaction
    - Steady-state feed concentrations CA0, CB0 enter at mixing point
    """
    F0 = params['F0']      # Fresh feed volumetric flow rate (m³/s)
    R = params['R']        # Recycle volumetric flow rate (m³/s)
    V1 = params['V1']      # Reactor 1 volume (m³)
    V2 = params['V2']      # Reactor 2 volume (m³)
    k = params['k']        # First-order rate constant (1/s)
    CA0 = params['CA0']    # Fresh feed concentration of A (mol/m³)
    CB0 = params['CB0']    # Fresh feed concentration of B (mol/m³)
    
    F_total = F0 + R       # Total flow through both reactors (m³/s)
    
    CA1, CB1, CA2, CB2 = y
    
    # Reactor 1 mass balances (A and B)
    dCA1_dt = (F0/V1)*(CA0 - CA1) + (R/V1)*(CA2 - CA1) - k*CA1
    dCB1_dt = (F0/V1)*(CB0 - CB1) + (R/V1)*(CB2 - CB1) + k*CA1
    
    # Reactor 2 mass balances (A and B)
    dCA2_dt = (F_total/V2)*CA1 - (F_total/V2)*CA2 - k*CA2
    dCB2_dt = (F_total/V2)*CB1 - (F_total/V2)*CB2 + k*CA2
    
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]