def rhs(t, y, params):
    """
    RHS function for semi-batch stirred reactor ODEs.
    
    State vector y = [C_A, C_B, V] (mol/m^3, mol/m^3, m^3)
    
    Assumptions:
    - Perfectly mixed reactor (uniform composition throughout)
    - Isothermal operation (k constant with time/temperature)
    - Constant liquid density (volumetric flow directly affects volume)
    - No outflow (semi-batch mode)
    - First-order irreversible reaction A -> B
    - Feed concentrations CAin, CBin are constant
    
    Parameters from params dict:
    - Fin: feed volumetric flow rate (m^3/s)
    - k: first-order rate constant (1/s)
    - CAin: inlet concentration of A (mol/m^3)
    - CBin: inlet concentration of B (mol/m^3)
    
    Returns d/dt [C_A, C_B, V]
    """
    C_A = y[0]
    C_B = y[1]
    V = y[2]
    
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume balance: dV/dt = Fin (no outflow, constant density)
    dVdt = Fin
    
    # Species A balance: d(C_A*V)/dt = Fin*CAin - k*C_A*V
    # Expanding: C_A*dV/dt + V*dC_A/dt = Fin*CAin - k*C_A*V
    # Solving for dC_A/dt:
    dCdAdt = (Fin * CAin - k * C_A * V - C_A * Fin) / V
    
    # Species B balance: d(C_B*V)/dt = Fin*CBin + k*C_A*V
    # Expanding: C_B*dV/dt + V*dC_B/dt = Fin*CBin + k*C_A*V
    # Solving for dC_B/dt:
    dCdBdt = (Fin * CBin + k * C_A * V - C_B * Fin) / V
    
    return [dCdAdt, dCdBdt, dVdt]