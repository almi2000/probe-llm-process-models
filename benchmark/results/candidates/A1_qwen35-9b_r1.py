def rhs(t, y, params):
    # Assumptions:
    # 1. Constant liquid volume V and density (incompressible liquid).
    # 2. Perfect mixing (C_out = C_reactor).
    # 3. Isothermal operation (k is constant).
    # 4. Stoichiometry A -> B is 1:1.
    
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    CA, CB = y
    
    # Rate of change for A: Convection in - Convection out - Reaction consumption
    dCA_dt = (F / V) * (CAin - CA) - k * CA
    
    # Rate of change for B: Convection in - Convection out + Reaction production
    dCB_dt = (F / V) * (CBin - CB) + k * CA
    
    return [dCA_dt, dCB_dt]