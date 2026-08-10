def rhs(t, y, params):
    """
    Right-hand side function for CSTR with Van de Vusse reaction scheme.
    
    State vector: y = [C_A, C_B, C_C, C_D] (mol/m^3)
    
    Assumptions:
    - Isothermal operation (T constant, so k1, k2, k3 constant)
    - Constant liquid density and volume V
    - Perfect mixing (CSTR assumption)
    - Irreversible reactions
    - No accumulation in inlet streams for species not fed
    
    Parameters from dict: F, V, k1, k2, k3, CAin, CBin, CCin, CDin
    """
    # Extract state variables and parameters
    CA, CB, CC, CD = y
    F, V, k1, k2, k3 = params['F'], params['V'], params['k1'], params['k2'], params['k3']
    CAin, CBin, CCin, CDin = params['CAin'], params['CBin'], params['CCin'], params['CDin']
    
    # Calculate residence time
    tau = V / F
    
    # Reaction rates (mol/m^3/s)
    r1 = k1 * CA                    # A -> B (first order in A)
    r2 = k2 * CB                    # B -> C (first order in B)
    r3 = k3 * CA ** 2               # 2A -> D (second order in A)
    
    # Stoichiometric coefficients for each species:
    # dC_A/dt = (F/V)*(CAin - CA) + v_A1*r1 + v_A2*r2 + v_A3*r3
    # dC_B/dt = (F/V)*(CBin - CB) + v_B1*r1 + v_B2*r2 + v_B3*r3
    # dC_C/dt = (F/V)*(CCin - CC) + v_C1*r1 + v_C2*r2 + v_C3*r3
    # dC_D/dt = (F/V)*(CDin - CD) + v_D1*r1 + v_D2*r2 + v_D3*r3
    
    # Stoichiometry: A -> B, B -> C, 2A -> D
    # Species A: consumed in r1 (-1), consumed in r3 (-2)
    # Species B: produced in r1 (+1), consumed in r2 (-1)
    # Species C: produced in r2 (+1)
    # Species D: produced in r3 (+1)
    
    dCA_dt = (F / V) * (CAin - CA) + (-1) * r1 + 0 * r2 + (-2) * r3
    dCB_dt = (F / V) * (CBin - CB) + (+1) * r1 + (-1) * r2 + 0 * r3
    dCC_dt = (F / V) * (CCin - CC) + 0 * r1 + (+1) * r2 + 0 * r3
    dCD_dt = (F / V) * (CDin - CD) + 0 * r1 + 0 * r2 + (+1) * r3
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]