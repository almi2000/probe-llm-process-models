def rhs(t, y, params):
    # Dynamic model of an isothermal, constant-volume, perfectly mixed CSTR
    # with irreversible first-order reaction A -> B (rate r = k * C_A).
    #
    # Assumptions:
    #  - Constant liquid volume V (accumulation = 0 => inlet vol. flow = outlet vol. flow = F).
    #  - Constant liquid density and isothermal operation (k is constant).
    #  - Perfect mixing: outlet concentrations equal reactor (bulk) concentrations C_A, C_B.
    #  - First-order kinetics in A only; 1 mol A consumed produces 1 mol B (stoichiometry 1:1).
    #  - Reaction occurs only in the liquid; F, V, k, CAin, CBin are constant (SI units:
    #    F in m^3/s, V in m^3, k in 1/s, concentrations in mol/m^3).

    C_A, C_B = y

    F    = params['F']       # volumetric flow rate, m^3/s
    V    = params['V']       # reactor liquid volume, m^3
    k    = params['k']       # first-order rate constant, 1/s
    CAin = params['CAin']    # inlet concentration of A, mol/m^3
    CBin = params['CBin']    # inlet concentration of B, mol/m^3

    r = k * C_A              # reaction rate of A -> B, mol/(m^3 s)

    # Component mole balances divided by V:
    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]
