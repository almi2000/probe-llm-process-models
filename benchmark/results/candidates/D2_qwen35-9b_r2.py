def rhs(t, y, params):
    """
    RHS function for CSTR with Van de Vusse kinetics
    
    State vector y = [CA, CB, CC, CD] (mol/m³) in this exact order
    
    Assumptions:
    - Isothermal operation (T constant, k values constant)
    - Constant liquid density (V constant)
    - Perfect mixing (CSTR assumption)
    - Irreversible reactions
    - Inlet concentrations are constant over time
    
    Parameters from dict: F, V, k1, k2, k3, CAin, CBin, CCin, CDin (SI units)
    """
    # Extract state variables
    CA = y[0]
    CB = y[1]
    CC = y[2]
    CD = y[3]
    
    # Extract parameters
    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    
    # Residence time (s)
    tau = V / F
    
    # Reaction rates (mol/(m³·s))
    r1 = k1 * CA
    r2 = k2 * CB
    r3 = k3 * CA**2
    
    # Net production/consumption rates for each species (mol/(m³·s))
    # Species A: consumed in rxn1 (-1) and rxn3 (-2)
    r_A = -r1 - 2*r3
    # Species B: produced in rxn1 (+1), consumed in rxn2 (-1)
    r_B = r1 - r2
    # Species C: produced in rxn2 (+1)
    r_C = r2
    # Species D: produced in rxn3 (+1)
    r_D = r3
    
    # Mass balance equations (dCi/dt = F/V*(Cin - Ci) + ri)
    dCA_dt = (F/V) * (CAin - CA) + r_A
    dCB_dt = (F/V) * (CBin - CB) + r_B
    dCC_dt = (F/V) * (CCin - CC) + r_C
    dCD_dt = (F/V) * (CDin - CD) + r_D
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]