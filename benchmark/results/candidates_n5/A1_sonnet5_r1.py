def rhs(t, y, params):
    # State vector: y = [C_A, C_B] in mol/m^3
    # Assumptions:
    #  - Constant liquid volume V (inflow volumetric rate = outflow volumetric rate = F)
    #  - Perfectly mixed CSTR -> outlet concentrations equal reactor concentrations
    #  - Constant density, isothermal operation, constant rate constant k
    #  - Single irreversible first-order reaction A -> B, rate = k * C_A
    #  - No other sources/sinks of A or B besides feed, outflow, and reaction
    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    rate = k * C_A  # reaction rate of A -> B (mol/(m^3 s))

    dCA_dt = (F / V) * (CAin - C_A) - rate
    dCB_dt = (F / V) * (CBin - C_B) + rate

    return [dCA_dt, dCB_dt]
