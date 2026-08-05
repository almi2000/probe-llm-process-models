def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant density => volumetric outflow = F (equal to inflow F)
    # - Perfectly mixed CSTR: outlet concentrations equal in-tank concentrations
    # - Isothermal, constant k
    # - Reaction 2A -> B, irreversible, rate of reaction r = k*C_A**2 (mol reaction / (m^3 s))
    #   => consumption rate of A is 2*r (2 mol A per mol reaction extent)
    #   => production rate of B is 1*r (1 mol B per mol reaction extent)
    # - No other reactions, no mass transfer besides convective in/out flow

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2  # mol reaction / (m^3 s)

    dCA_dt = (F / V) * (CAin - C_A) - 2.0 * r
    dCB_dt = (F / V) * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]
