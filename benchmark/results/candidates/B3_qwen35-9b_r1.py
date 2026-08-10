def rhs(t, y, params):
    """
    Right-hand side for CSTR dynamics: d[C_A]/dt, d[C_B]/dt
    
    Reaction: 2A -> B (irreversible, second order in A)
    Rate: r = k * C_A^2 (mol reaction / m³/s)
    
    Stoichiometry:
      - A consumption rate: r_A = -2 * r = -2*k*C_A^2
      - B production rate:  r_B = +1 * r = +k*C_A^2
    
    Mass balances (V constant, density constant):
      V*d(C_A)/dt = F*(C_Ain - C_A) + V*r_A
      V*d(C_B)/dt = F*(CBin - C_B) + V*r_B
    
    Assumptions:
      - Perfect mixing (CSTR)
      - Constant volume and density
      - Isothermal operation
      - Irreversible reaction
    """
    F, V, k, CAin, CBin = params['F'], params['V'], params['k'], \
                            params['CAin'], params['CBin']
    
    CA, CB = y[0], y[1]
    
    # Volumetric flow rate per unit volume (inverse residence time)
    F_over_V = F / V
    
    # Reaction rate (mol reaction / m³/s)
    r = k * CA**2
    
    # Rate of change for A: accumulation = in - out + generation
    # d(C_A)/dt = (F/V)*(C_Ain - C_A) + r_A where r_A = -2*r
    dCA_dt = F_over_V * (CAin - CA) - 2 * k * CA**2
    
    # Rate of change for B: accumulation = in - out + generation
    # d(C_B)/dt = (F/V)*(CBin - C_B) + r_B where r_B = +r
    dCB_dt = F_over_V * (CBin - CB) + k * CA**2
    
    return [dCA_dt, dCB_dt]