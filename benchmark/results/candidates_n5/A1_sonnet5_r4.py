def rhs(t, y, params):
    # Assumptions:
    # - Constant volume V, constant volumetric flow F (in = out), constant density.
    # - Perfectly mixed CSTR: outlet concentrations equal reactor (internal) concentrations.
    # - Single irreversible first-order reaction A -> B, rate = k * C_A (mol/(m^3 s)).
    # - No other reactions, no volume change on reaction, isothermal so k is constant.
    # - y = [C_A, C_B] in mol/m^3.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A  # rate of consumption of A / formation of B

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]
