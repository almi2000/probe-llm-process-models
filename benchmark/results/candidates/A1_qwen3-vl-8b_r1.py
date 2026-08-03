def rhs(t, y, params):
    # State vector: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y
    # Parameters: F (m^3/s), V (m^3), k (1/s), CAin (mol/m^3), CBin (mol/m^3)
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Mass balance for species A: d(C_A)/dt = (F/V)*(C_Ain - C_A) - k*C_A
    # Mass balance for species B: d(C_B)/dt = (F/V)*(C_Bin - C_B) + k*C_A
    # Assumption: Perfect mixing, constant volume, isothermal, constant density
    dC_A_dt = (F/V) * (CAin - C_A) - k * C_A
    dC_B_dt = (F/V) * (CBin - C_B) + k * C_A
    
    return [dC_A_dt, dC_B_dt]