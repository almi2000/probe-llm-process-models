def rhs(t, y, params):
    """
    CSTR mole balance ODE RHS for 5-species reaction network.
    
    Assumptions:
    - Isothermal operation (T constant, k values constant)
    - Constant liquid density and volume V
    - Perfect mixing (C_out = C in reactor)
    - Irreversible reactions with mass-action kinetics
    - State vector y = [C_A, C_B, C_C, C_D, C_E] in mol/m^3
    
    Reaction stoichiometry:
    R1: 2B -> C + 2E   (r1 = k1*C_B^2)
    R2: A -> E         (r2 = k2*C_A)
    R3: B -> C + D     (r3 = k3*C_B)
    R4: B -> A + D     (r4 = k4*C_B)
    
    Mole balance: dC_i/dt = (F/V)*(C_in,i - C_i) + sum(ν_ij * r_j)
    """
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']
    
    C_A, C_B, C_C, C_D, C_E = y
    
    # Reaction rates (mass-action kinetics)
    r1 = k1 * C_B**2  # R1: 2B -> C + 2E
    r2 = k2 * C_A     # R2: A -> E
    r3 = k3 * C_B     # R3: B -> C + D
    r4 = k4 * C_B     # R4: B -> A + D
    
    # Species A balance: ν_A1=0, ν_A2=-1, ν_A3=0, ν_A4=+1
    dC_A_dt = (F/V) * (CAin - C_A) - r2 + r4
    
    # Species B balance: ν_B1=-2, ν_B2=0, ν_B3=-1, ν_B4=-1
    dC_B_dt = (F/V) * (CBin - C_B) - 2*r1 - r3 - r4
    
    # Species C balance: ν_C1=+1, ν_C2=0, ν_C3=+1, ν_C4=0
    dC_C_dt = (F/V) * (CCin - C_C) + r1 + r3
    
    # Species D balance: ν_D1=0, ν_D2=0, ν_D3=+1, ν_D4=+1
    dC_D_dt = (F/V) * (CDin - C_D) + r3 + r4
    
    # Species E balance: ν_E1=+2, ν_E2=+1, ν_E3=0, ν_E4=0
    dC_E_dt = (F/V) * (CEin - C_E) + 2*r1 + r2
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]