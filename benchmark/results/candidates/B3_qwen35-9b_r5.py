def rhs(t, y, params):
    """
    Right-hand side function for CSTR with reaction 2A -> B
    
    State vector y = [C_A, C_B] (mol/m^3)
    Reaction: 2A -> B, second order in A with rate r = k*CA^2 (mol of reaction per m^3 per s)
    
    Assumptions:
    - Constant liquid volume V (incompressible flow)
    - Isothermal operation (k constant)
    - Perfect mixing (C_A = C_A_out, C_B = C_B_out)
    - Density constant (volumetric flow rate F constant)
    - r is the rate of reaction events; stoichiometry: 2 mol A consumed per 1 mol B produced
    
    Mass balances:
    d(CA)/dt = (F/V)*(CAin - CA) - 2*k*CA^2   (A consumption via stoichiometry)
    d(CB)/dt = (F/V)*(CBin - CB) + k*CA^2     (B production via stoichiometry)
    """
    F, V, k, CAin, CBin = params
    
    CA, CB = y[0], y[1]
    
    # Residence time
    tau = V / F
    
    # Rate of reaction events per unit volume
    r = k * CA**2
    
    # Stoichiometry: 2A -> B means 2 mol A consumed per 1 mol reaction, 
    # and 1 mol B produced per 1 mol reaction
    dCA_dt = (F / V) * (CAin - CA) - 2 * r
    dCB_dt = (F / V) * (CBin - CB) + r
    
    return [dCA_dt, dCB_dt]