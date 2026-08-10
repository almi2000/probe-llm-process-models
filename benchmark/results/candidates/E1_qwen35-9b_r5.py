def rhs(t, y, params):
    """
    RHS function for CSTR species concentration ODEs.
    
    State vector y = [C_A, C_B, C_C, C_D, C_E] (mol/m^3)
    
    Assumptions:
    - Isothermal operation (T constant, k values constant)
    - Constant liquid density and volume V
    - Perfectly mixed (uniform composition throughout reactor)
    - Irreversible reactions with mass-action kinetics
    - No heat effects considered (isothermal)
    """
    F = params['F']      # Volumetric flow rate (m^3/s)
    V = params['V']      # Reactor volume (m^3)
    k1 = params['k1']    # Rate constant R1 (m^3/(mol*s))
    k2 = params['k2']    # Rate constant R2 (1/s)
    k3 = params['k3']    # Rate constant R3 (1/s)
    k4 = params['k4']    # Rate constant R4 (1/s)
    
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']
    
    # Current concentrations from state vector y
    CA, CB, CC, CD, CE = y
    
    # Reaction rates (mass-action kinetics)
    r1 = k1 * CB**2      # R1: 2B -> C + 2E
    r2 = k2 * CA         # R2: A -> E
    r3 = k3 * CB         # R3: B -> C + D
    r4 = k4 * CB         # R4: B -> A + D
    
    # Stoichiometric coefficients (products positive, reactants negative)
    # R1: 2B->C+2E: A:0, B:-2, C:+1, D:0, E:+2
    # R2: A->E:     A:-1, B:0, C:0, D:0, E:+1
    # R3: B->C+D:   A:0, B:-1, C:+1, D:+1, E:0
    # R4: B->A+D:   A:+1, B:-1, C:0, D:+1, E:0
    
    # Net generation rates for each species (mol/(m^3*s))
    r_A = -r2 + r4       # A consumed by R2, produced by R4
    r_B = -2*r1 - r3 - r4  # B consumed by all reactions (2 in R1)
    r_C = r1 + r3        # C produced by R1 and R3
    r_D = r3 + r4        # D produced by R3 and R4
    r_E = 2*r1 + r2      # E produced by R1 (2 per reaction) and R2
    
    # Volumetric flow rate ratio (space velocity term)
    tau = F / V
    
    # Species accumulation rates: dC/dt = (F/V)*(C_in - C) + r_generation
    dCA_dt = tau * (CAin - CA) + r_A
    dCB_dt = tau * (CBin - CB) + r_B
    dCC_dt = tau * (CCin - CC) + r_C
    dCD_dt = tau * (CDin - CD) + r_D
    dCE_dt = tau * (CEin - CE) + r_E
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]