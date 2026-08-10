def rhs(t, y, params):
    """
    RHS function for Van de Vusse CSTR model.
    
    State vector y = [C_A, C_B, C_C, C_D] (mol/m³)
    
    Assumptions:
    - Isothermal operation (T constant, so k values are constant)
    - Constant liquid density and volume
    - Perfect mixing (uniform composition throughout reactor)
    - Irreversible reactions
    - No accumulation of heat effects considered
    
    Parameters dict keys: F, V, k1, k2, k3, CAin, CBin, CCin, CDin
    """
    # Extract state variables
    CA = y[0]
    CB = y[1]
    CC = y[2]
    CD = y[3]
    
    # Extract parameters
    F = params['F']      # Volumetric flow rate (m³/s)
    V = params['V']      # Reactor volume (m³)
    k1 = params['k1']    # Rate constant for A -> B (1/s)
    k2 = params['k2']    # Rate constant for B -> C (1/s)
    k3 = params['k3']    # Rate constant for 2A -> D (m³/(mol·s))
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    
    # Space time tau = V/F
    tau = V / F
    
    # Reaction rates (mol/(m³·s))
    r1 = k1 * CA          # A -> B
    r2 = k2 * CB          # B -> C
    r3 = k3 * CA**2       # 2A -> D
    
    # Stoichiometric coefficients for each species in each reaction:
    # Reaction 1 (A->B): A:-1, B:+1, C:0, D:0
    # Reaction 2 (B->C): A:0, B:-1, C:+1, D:0
    # Reaction 3 (2A->D): A:-2, B:0, C:0, D:+1
    
    # Net reaction rates for each species
    r_A = -r1 - 2*r3      # A consumed in r1 and r3
    r_B = r1 - r2         # B produced in r1, consumed in r2
    r_C = r2              # C produced in r2
    r_D = r3              # D produced in r3
    
    # ODEs: dC_i/dt = (F/V)*(C_ii - C_i) + r_i
    dCA_dt = (1/tau)*(CAin - CA) + r_A
    dCB_dt = (1/tau)*(CBin - CB) + r_B
    dCC_dt = (1/tau)*(CCin - CC) + r_C
    dCD_dt = (1/tau)*(CDin - CD) + r_D
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]