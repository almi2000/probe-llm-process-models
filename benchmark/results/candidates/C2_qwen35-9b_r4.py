def rhs(t, y, params):
    """
    RHS function for two CSTRs in series with recycle for scipy.integrate.solve_ivp.
    
    State vector y = [CA1, CB1, CA2, CB2] (mol/m^3) for reactors 1 then 2.
    
    Assumptions:
    - Isothermal operation (constant k)
    - Constant liquid density (constant volumetric flow rates throughout)
    - Perfectly mixed CSTRs (uniform concentration in each reactor)
    - First-order irreversible reaction A -> B with rate rA = -k*CA, rB = +k*CA
    - Recycle stream has same composition as reactor 2 outlet (steady recycle assumption)
    - Constant volume reactors V1 and V2
    
    Parameters dict keys: F0, R, V1, V2, k, CA0, CB0 (all SI units)
    """
    F0 = params['F0']      # Fresh feed volumetric flow rate (m^3/s)
    R = params['R']        # Recycle volumetric flow rate (m^3/s)
    V1 = params['V1']      # Reactor 1 volume (m^3)
    V2 = params['V2']      # Reactor 2 volume (m^3)
    k = params['k']        # Rate constant (1/s)
    CA0 = params['CA0']    # Fresh feed concentration of A (mol/m^3)
    CB0 = params['CB0']    # Fresh feed concentration of B (mol/m^3)
    
    # Total flow rate through reactors (constant density assumption)
    Q1 = F0 + R
    
    # Mixing point concentrations (fresh feed mixed with recycle from reactor 2 outlet)
    CA_in = (F0 * CA0 + R * y[2]) / Q1  # y[2] is CA2 from reactor 2 outlet
    CB_in = (F0 * CB0 + R * y[3]) / Q1  # y[3] is CB2 from reactor 2 outlet
    
    # Reactor 1 mass balances: d(Ci)/dt = (Q/V)*(C_in - C) + r_i/ρ
    # For A: consumption by reaction, for B: production from A conversion
    dCA1_dt = (Q1/V1) * (CA_in - y[0]) - k * y[0]
    dCB1_dt = (Q1/V1) * (CB_in - y[1]) + k * y[0]
    
    # Reactor 2 mass balances: inlet is reactor 1 outlet
    dCA2_dt = (Q1/V2) * (y[0] - y[2]) - k * y[2]
    dCB2_dt = (Q1/V2) * (y[1] - y[3]) + k * y[2]
    
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]