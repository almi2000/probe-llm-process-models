def rhs(t, y, params):
    F, V, k, CAin, CBin = params.values()  # unpack parameters
    
    # Assuming constant inlet concentrations and volumetric flow rate
    dC_A_dt = -k * y[0] * y[0]
    dC_B_dt = k * y[0] ** 2
    
    return [dC_A_dt, dC_B_dt]