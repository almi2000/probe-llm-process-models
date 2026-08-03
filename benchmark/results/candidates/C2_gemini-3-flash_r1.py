def rhs(t, y, params):
    """
    Calculates the right-hand side of the ODEs for two CSTRs in series with recycle.
    
    State vector y:
    y[0] = CA1 (Concentration of A in Reactor 1, mol/m^3)
    y[1] = CB1 (Concentration of B in Reactor 1, mol/m^3)
    y[2] = CA2 (Concentration of A in Reactor 2, mol/m^3)
    y[3] = CB2 (Concentration of B in Reactor 2, mol/m^3)
    
    Assumptions:
    1. Constant liquid density (volumetric flow rates are additive).
    2. Perfectly mixed reactors (ideal CSTR behavior).
    3. Isothermal operation (rate constant k is constant).
    4. Constant liquid volumes V1 and V2 (perfect level control).
    5. Irreversible first-order reaction A -> B.
    """
    
    # Unpack state variables
    CA1, CB1, CA2, CB2 = y
    
    # Unpack parameters
    F0 = params['F0']   # Fresh feed volumetric flow rate (m^3/s)
    R = params['R']     # Recycle volumetric flow rate (m^3/s)
    V1 = params['V1']   # Volume of Reactor 1 (m^3)
    V2 = params['V2']   # Volume of Reactor 2 (m^3)
    k = params['k']     # First-order rate constant (1/s)
    CA0 = params['CA0'] # Inlet concentration of A (mol/m^3)
    CB0 = params['CB0'] # Inlet concentration of B (mol/m^3)
    
    # Total volumetric flow rate through the reactors
    F_total = F0 + R
    
    # Reactor 1 Mass Balances
    # Accumulation = (Feed + Recycle) - Outlet - Reaction
    # dCA1/dt = (F0*CA0 + R*CA2 - (F0+R)*CA1) / V1 - k*CA1
    dCA1dt = (F0 * CA0 + R * CA2 - F_total * CA1) / V1 - k * CA1
    # dCB1/dt = (F0*CB0 + R*CB2 - (F0+R)*CB1) / V1 + k*CA1
    dCB1dt = (F0 * CB0 + R * CB2 - F_total * CB1) / V1 + k * CA1
    
    # Reactor 2 Mass Balances
    # Accumulation = Inlet - Outlet - Reaction
    # dCA2/dt = ((F0+R)*CA1 - (F0+R)*CA2) / V2 - k*CA2
    dCA2dt = (F_total * (CA1 - CA2)) / V2 - k * CA2
    # dCB2/dt = ((F0+R)*CB1 - (F0+R)*CB2) / V2 + k*CA2
    dCB2dt = (F_total * (CB1 - CB2)) / V2 + k * CA2
    
    return [dCA1dt, dCB1dt, dCA2dt, dCB2dt]