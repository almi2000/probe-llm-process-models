def rhs(t, y, params):
    """
    RHS function for semi-batch stirred reactor ODE system.
    
    State vector y = [C_A, C_B, V] (mol/m³, mol/m³, m³)
    
    Assumptions:
    - Perfect mixing (uniform concentration throughout reactor)
    - Isothermal operation (constant k)
    - Constant liquid density (volume change only from inflow)
    - No outflow (semi-batch operation)
    - First-order irreversible reaction A -> B
    
    Parameters from dict: Fin, k, CAin, CBin (SI units)
    """
    C_A, C_B, V = y
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume balance: dV/dt = Fin (no outflow)
    dVdt = Fin
    
    # Species A balance from accumulation = inflow - reaction consumption
    # d(C_A*V)/dt = Fin*CAin - k*C_A*V
    # V*dC_A/dt + C_A*dV/dt = Fin*CAin - k*C_A*V
    # dC_A/dt = (Fin*CAin - k*C_A*V - C_A*Fin) / V
    dC_Ad_t = (Fin * CAin - k * C_A * V - C_A * Fin) / V
    
    # Species B balance from accumulation = inflow + reaction production
    # d(C_B*V)/dt = Fin*CBin + k*C_A*V
    # V*dC_B/dt + C_B*dV/dt = Fin*CBin + k*C_A*V
    # dC_B/dt = (Fin*CBin + k*C_A*V - C_B*Fin) / V
    dC_Bdt = (Fin * CBin + k * C_A * V - C_B * Fin) / V
    
    return [dC_Ad_t, dC_Bdt, dVdt]