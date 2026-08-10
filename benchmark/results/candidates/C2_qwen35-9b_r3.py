def rhs(t, y, params):
    """
    ODE right-hand side for two CSTRs in series with recycle.
    
    State vector: y = [CA1, CB1, CA2, CB2] (mol/m^3)
    
    Assumptions:
    - Constant liquid density (F_out = F_in at each reactor)
    - Perfectly mixed isothermal CSTRs
    - Irreversible first-order reaction A -> B with rate r_A = k * CA
    - Fresh feed enters mixing point, recycle from reactor 2 outlet returns to mixing point
    - Constant volume V1 and V2 for reactors 1 and 2 respectively
    
    Mass balances:
    Reactor 1: V1*d(CA1)/dt = (F0 + R)*CA_mix - (F0 + R)*CA1 - k*CA1*V1
    Reactor 2: V2*d(CA2)/dt = (F0 + R)*CA1 - (F0 + R)*CA2 - k*CA2*V2
    
    Where CA_mix = (F0*CA0 + R*CA2)/(F0 + R) at mixing point
    """
    # Extract parameters
    F0 = params['F0']      # Fresh feed volumetric flow rate (m^3/s)
    R = params['R']        # Recycle volumetric flow rate (m^3/s)
    V1 = params['V1']      # Reactor 1 volume (m^3)
    V2 = params['V2']      # Reactor 2 volume (m^3)
    k = params['k']        # Reaction rate constant (1/s)
    CA0 = params['CA0']    # Fresh feed concentration of A (mol/m^3)
    CB0 = params['CB0']    # Fresh feed concentration of B (mol/m^3)
    
    # State variables
    CA1, CB1, CA2, CB2 = y
    
    # Total flow rate through reactors (constant density assumption)
    F_total = F0 + R
    
    # Mixing point concentrations (fresh feed + recycle stream)
    CA_mix = (F0 * CA0 + R * CA2) / F_total
    CB_mix = (F0 * CB0 + R * CB2) / F_total
    
    # Reactor 1 mass balances
    dCA1_dt = (F_total / V1) * CA_mix - (F_total / V1) * CA1 - k * CA1
    dCB1_dt = (F_total / V1) * CB_mix - (F_total / V1) * CB1 + k * CA1
    
    # Reactor 2 mass balances
    dCA2_dt = (F_total / V2) * CA1 - (F_total / V2) * CA2 - k * CA2
    dCB2_dt = (F_total / V2) * CB1 - (F_total / V2) * CB2 + k * CA2
    
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]