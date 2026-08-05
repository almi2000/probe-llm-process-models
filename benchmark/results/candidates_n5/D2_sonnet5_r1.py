def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid volume V and constant volumetric flow F in = F out = F.
    # - Constant density, isothermal, perfectly mixed (ideal CSTR), constant kinetic
    #   rate constants k1, k2, k3.
    # - Reaction stoichiometry/rates: A->B (r1=k1*CA), B->C (r2=k2*CB),
    #   2A->D (r3=k3*CA**2), with A consumed by r1 and by 2*r3 (2 mol A per mol D).
    # - No accumulation of total volume; simple component mole balances:
    #   V*dCi/dt = F*(Ci_in - Ci) + V*Ri.

    CA, CB, CC, CD = y

    F = params['F']
    V = params['V']
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']

    tau_inv = F / V

    r1 = k1 * CA
    r2 = k2 * CB
    r3 = k3 * CA**2

    dCA_dt = tau_inv * (CAin - CA) - r1 - 2.0 * r3
    dCB_dt = tau_inv * (CBin - CB) + r1 - r2
    dCC_dt = tau_inv * (CCin - CC) + r2
    dCD_dt = tau_inv * (CDin - CD) + r3

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt]
