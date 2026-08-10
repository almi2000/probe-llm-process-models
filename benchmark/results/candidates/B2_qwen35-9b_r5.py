def rhs(t, y, params):
    """
    RHS for semi-batch stirred reactor with A -> B first-order irreversible reaction.
    
    State vector: y = [C_A, C_B, V] (mol/m^3, mol/m^3, m^3)
    Parameters dict keys: Fin, k, CAin, CBin
    
    Assumptions:
    - Perfectly mixed reactor (uniform concentration throughout)
    - Isothermal operation (k constant)
    - Constant liquid density
    - No outflow (semi-batch with feed only)
    - First-order irreversible reaction A -> B with rate r = k*C_A
    """
    CA, CB, V = y
    
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume balance: dV/dt = Fin (no outflow)
    dVdt = Fin
    
    # Species A mass balance: d(C_A*V)/dt = F_in*C_Ain - k*C_A*V
    # Expanding: C_A*dV/dt + V*dC_A/dt = F_in*C_Ain - k*C_A*V
    # Solving for dC_A/dt:
    dCAdt = Fin * (CAin - CA) / V - k * CA
    
    # Species B mass balance: d(C_B*V)/dt = F_in*CBin + k*C_A*V
    # Expanding: C_B*dV/dt + V*dC_B/dt = F_in*CBin + k*C_A*V
    # Solving for dC_B/dt:
    dBdt = Fin * (CBin - CB) / V + k * CA
    
    return [dCAdt, dBdt, dVdt]