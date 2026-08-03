def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V => inlet flow F equals outlet flow (perfect mixing).
    # - Constant density / no volume change; isothermal, so k fixed.
    # - Rate law: second order in A with rate constant k defined as the rate of
    #   DISAPPEARANCE of A, i.e. -r_A = k * C_A^2  (k in m^3/(mol*s)).
    # - Stoichiometry 2 A -> 1 B implies rate of formation of B is half the rate of
    #   disappearance of A: r_B = 0.5 * k * C_A^2.

    C_A, C_B = y

    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    tau_inv = F / V  # inverse residence time

    r_consumption_A = k * C_A**2      # rate of A consumed by reaction
    r_formation_B = 0.5 * k * C_A**2  # rate of B formed by reaction (2A -> B)

    dCA_dt = tau_inv * (CAin - C_A) - r_consumption_A
    dCB_dt = tau_inv * (CBin - C_B) + r_formation_B

    return [dCA_dt, dCB_dt]
