def rhs(t, y, params):
    # State: y = [C_A, C_B] in mol/m^3
    C_A, C_B = y

    F = params['F']        # volumetric flow rate (m^3/s)
    V = params['V']        # constant liquid volume (m^3)
    k = params['k']        # rate constant (m^3/(mol*s)), since r = k*C_A^2
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)

    # Assumptions:
    # - Perfectly mixed, constant V => outlet volumetric flow = inlet F
    #   (constant density, isothermal, constant volume).
    # - Outlet concentrations equal in-reactor concentrations (CSTR).
    # - Reaction rate r = k*C_A^2 counts "moles of reaction" per m^3 per s.
    #   Reaction 2A -> B: A is consumed at 2*r, B is produced at 1*r.

    r = k * C_A**2  # mol of reaction per m^3 per s

    # Species balances (accumulation = in - out + generation):
    dCA_dt = F / V * (CAin - C_A) - 2.0 * r
    dCB_dt = F / V * (CBin - C_B) + 1.0 * r

    return [dCA_dt, dCB_dt]
