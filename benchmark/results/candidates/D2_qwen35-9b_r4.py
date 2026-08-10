def rhs(t, y, params):
    """
    RHS for Van de Vusse reaction scheme in CSTR.
    
    State vector: y = [C_A, C_B, C_C, C_D] (mol/m³)
    
    Assumptions:
    - Isothermal operation (k1, k2, k3 constant)
    - Constant liquid volume V and density
    - Perfect mixing (outlet concentrations = reactor concentrations)
    - Irreversible reactions
    - Liquid phase with constant volumetric flow rate F
    
    Stoichiometry:
    A -> B        : r1 = k1*C_A
    B -> C        : r2 = k2*C_B
    2A -> D       : r3 = k3*C_A**2 (2 moles A consumed per mole D)
    
    Species balances (dC_i/dt = dilution + net reaction):
    dC_A/dt = (F/V)*(CAin - C_A) - k1*C_A - 2*k3*C_A**2
    dC_B/dt = (F/V)*(CBin - C_B) + k1*C_A - k2*C_B
    dC_C/dt = (F/V)*(CCin - C_C) + k2*C_B
    dC_D/dt = (F/V)*(CDin - C_D) + k3*C_A**2
    """
    F, V, k1, k2, k3, CAin, CBin, CCin, CDin = params
    
    # Space velocity (inverse residence time)
    tau_inv = F / V
    
    # State variables
    CA, CB, CC, CD = y
    
    # Reaction rates
    r1 = k1 * CA
    r2 = k2 * CB
    r3 = k3 * CA**2
    
    # Species balances (dilution + net production/consumption)
    dCA_dt = tau_inv * (CAin - CA) - r1 - 2 * r3
    dCB_dt = tau_inv * (CBin - CB) + r1 - r2
    dCC_dt = tau_inv * (CCin - CC) + r2
    dCD_dt = tau_inv * (CDin - CD) + r3
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]