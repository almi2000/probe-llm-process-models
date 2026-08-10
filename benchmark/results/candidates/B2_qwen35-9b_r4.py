def rhs(t, y, params):
    # State vector: y = [C_A, C_B, V] (mol/m^3, mol/m^3, m^3)
    # Assumptions:
    # - Perfectly mixed reactor (uniform concentrations throughout)
    # - Isothermal operation (constant reaction rate constant k)
    # - Constant liquid density (volumetric flow rates are constant)
    # - No outflow (semi-batch with feed only, volume increases over time)
    # - First-order irreversible reaction: A -> B with rate r_A = k * C_A
    
    CA, CB, V = y[0], y[1], y[2]
    Fin = params['Fin']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Volume balance: dV/dt = F_in (feed in, no outflow)
    dVdt = Fin
    
    # Species A mass balance: V*dC_A/dt = F_in*C_Ain - r_A*V
    # where r_A = k*C_A (first-order reaction)
    # => dC_A/dt = (F_in*C_Ain)/V - k*C_A
    dCAdt = (Fin * CAin) / V - k * CA
    
    # Species B mass balance: V*dC_B/dt = F_in*C_Bin + r_A*V
    # where B is produced from A at rate r_A = k*C_A
    # => dC_B/dt = (F_in*C_Bin)/V + k*C_A
    dCBdt = (Fin * CBin) / V + k * CA
    
    return [dCAdt, dCBdt, dVdt]