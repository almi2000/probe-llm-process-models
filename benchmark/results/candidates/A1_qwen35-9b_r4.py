def rhs(t, y, params):
    """
    Right-hand side function for CSTR with irreversible first-order reaction A -> B
    
    State vector y = [C_A, C_B] in mol/m^3
    
    Assumptions:
    - Constant liquid volume V (given)
    - Perfect mixing (CSTR assumption)
    - Isothermal operation (k constant)
    - Constant density (no volume change due to reaction)
    - Irreversible first-order reaction A -> B
    - Feed concentrations are constant
    
    Parameters read from dict: F, V, k, CAin, CBin (SI units)
    
    Returns: dy/dt = [dCA/dt, dCB/dt]
    """
    F = params['F']  # volumetric flow rate m^3/s
    V = params['V']  # reactor volume m^3
    k = params['k']  # reaction rate constant 1/s
    CAin = params['CAin']  # inlet concentration of A mol/m^3
    CBin = params['CBin']  # inlet concentration of B mol/m^3
    
    C_A = y[0]  # concentration of A in reactor mol/m^3
    C_B = y[1]  # concentration of B in reactor mol/m^3
    
    D = F / V  # dilution rate 1/s
    
    dCA_dt = D * (CAin - C_A) - k * C_A
    dCB_dt = D * (CBin - C_B) + k * C_A
    
    return [dCA_dt, dCB_dt]