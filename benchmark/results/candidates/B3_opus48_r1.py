def rhs(t, y, params):
    # State: y = [C_A, C_B] in mol/m^3.
    # Model: isothermal, perfectly-mixed CSTR, constant liquid volume V and
    # constant density => volumetric outflow = inflow = F.
    #
    # Reaction: 2A -> B, irreversible, second order in A.
    # Reaction rate (per unit volume): r = k * C_A^2, k in m^3/(mol s).
    # Stoichiometry: A consumed at 2*r, B produced at 1*r.
    #
    # Assumptions:
    #  - Perfect mixing: outlet concentrations equal reactor bulk concentrations.
    #  - Constant V and density => F_out = F_in = F, dilution term (F/V)*(C_in - C).
    #  - Isothermal => k constant.
    #  - Rate defined as r = k*C_A^2, so A's consumption carries the stoichiometric factor 2.

    C_A, C_B = y

    F = params['F']       # m^3/s
    V = params['V']       # m^3
    k = params['k']       # m^3/(mol*s), second-order rate constant
    CAin = params['CAin'] # mol/m^3
    CBin = params['CBin'] # mol/m^3

    tau_inv = F / V       # 1/s, inverse residence time

    r = k * C_A**2        # mol/(m^3*s), rate of reaction 2A -> B

    dC_A = tau_inv * (CAin - C_A) - 2.0 * r
    dC_B = tau_inv * (CBin - C_B) + 1.0 * r

    return [dC_A, dC_B]
