def rhs(t, y, params):
    """
    Right-hand side function for CSTR dynamics (A -> B).
    
    Assumptions:
      - Constant density and volume V implies constant volumetric flow rate F.
      - Perfect mixing implies outlet concentrations equal reactor concentrations.
      - Isothermal conditions imply k is constant.
      - Reaction A -> B is irreversible first-order with 1:1 stoichiometry.
    """
    F = params['F']
    V = params['V']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    CA = y[0]
    CB = y[1]

    # Mass balance for A: Accumulation = In - Out + Generation
    # d(CA)/dt = (F/V)*(CAin - CA) - k*CA
    dCA_dt = (F / V) * (CAin - CA) - k * CA

    # Mass balance for B: Accumulation = In - Out + Generation
    # d(CB)/dt = (F/V)*(CBin - CB) + k*CA
    dCB_dt = (F / V) * (CBin - CB) + k * CA

    return [dCA_dt, dCB_dt]