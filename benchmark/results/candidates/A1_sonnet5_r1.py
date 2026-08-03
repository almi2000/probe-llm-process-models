def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V (inflow volumetric rate = outflow volumetric rate = F)
    # - Perfect mixing: reactor concentrations equal outlet concentrations
    # - Constant density, isothermal operation -> rate constant k is constant
    # - Single irreversible first-order reaction A -> B, rate r = k * C_A
    # - B is inert except for being produced stoichiometrically (1:1) from A
    # - F, V, k, CAin, CBin are constant in time
    C_A, C_B = y

    F = params["F"]
    V = params["V"]
    k = params["k"]
    CAin = params["CAin"]
    CBin = params["CBin"]

    r = k * C_A  # reaction rate (mol/(m^3 s)), consumption of A / production of B

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]
