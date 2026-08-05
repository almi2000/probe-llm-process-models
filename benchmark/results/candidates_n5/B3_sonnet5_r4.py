def rhs(t, y, params):
    # Assumptions:
    # - Constant volume V, constant density => outlet volumetric flow = inlet volumetric flow = F
    #   (no volume change on reaction, no net density change).
    # - Perfectly mixed CSTR: outlet concentrations equal in-tank concentrations C_A, C_B.
    # - Reaction 2A -> B, irreversible, second order in A: volumetric reaction rate r = k*C_A**2
    #   (mol of reaction extent per m^3 per s).
    # - Stoichiometry: consumption of A is 2 mol per mol of reaction extent, production of B is
    #   1 mol per mol of reaction extent.
    # - k, F, V, CAin, CBin are constant (isothermal, single reaction, no side reactions).
    # - No mass transfer other than convective in/out flow; no diffusion terms.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    r = k * C_A**2  # mol reaction / (m^3 s)

    dCA_dt = (F / V) * (CAin - C_A) - 2.0 * r
    dCB_dt = (F / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]
