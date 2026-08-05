def rhs(t, y, params):
    # Unpack state (mol/m^3), in the exact order [C_A, C_B]
    C_A, C_B = y

    # Parameters (SI units)
    F    = params['F']      # volumetric flow rate in = out, m^3/s (constant V, constant density)
    V    = params['V']      # constant liquid volume, m^3
    k    = params['k']      # rate constant, r = k*C_A**2, units (m^3/mol/s)
    CAin = params['CAin']   # inlet concentration of A, mol/m^3
    CBin = params['CBin']   # inlet concentration of B, mol/m^3

    # Assumptions:
    #  - Constant density + constant V  => outlet volumetric flow = inlet flow = F
    #  - Perfectly mixed: outlet concentrations equal reactor (state) concentrations
    #  - Isothermal, constant k (no energy balance needed)
    #  - Reaction 2A -> B, rate r = k*C_A**2 is the reaction rate (mol reaction / m^3 / s):
    #       consumption of A: 2 mol A per reaction event  -> dC_A/dt loss = 2*r
    #       production  of B: 1 mol B per reaction event  -> dC_B/dt gain = 1*r
    r = k * C_A**2

    # Species mole balances per unit volume:
    dCA_dt = (F / V) * (CAin - C_A) - 2.0 * r
    dCB_dt = (F / V) * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]
