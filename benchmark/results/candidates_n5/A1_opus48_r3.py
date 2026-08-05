def rhs(t, y, params):
    # Unpack state (mol/m^3): A and B concentrations in the well-mixed reactor
    C_A, C_B = y

    # Parameters (SI units)
    F = params['F']        # volumetric flow rate [m^3/s]
    V = params['V']        # constant liquid volume [m^3]
    k = params['k']        # first-order rate constant [1/s]
    CAin = params['CAin']  # inlet concentration of A [mol/m^3]
    CBin = params['CBin']  # inlet concentration of B [mol/m^3]

    # Assumptions:
    # - Constant liquid volume V (inlet flow = outlet flow = F), constant density.
    # - Perfectly mixed => outlet concentrations equal reactor concentrations.
    # - Isothermal => k constant. Reaction A -> B is irreversible, first order in A.
    # - Reaction rate r = k * C_A [mol/(m^3 s)]; A consumed, B produced 1:1.
    # - tau = V / F is the mean residence time.

    r = k * C_A  # reaction rate of A consumption

    dCA_dt = F / V * (CAin - C_A) - r
    dCB_dt = F / V * (CBin - C_B) + r

    return [dCA_dt, dCB_dt]
