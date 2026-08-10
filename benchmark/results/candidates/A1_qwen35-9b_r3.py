def rhs(t, y, params):
    # Parameters (SI units)
    F = params['F']       # Volumetric flow rate [m^3/s]
    V = params['V']       # Reactor volume [m^3]
    k = params['k']       # Rate constant [1/s]
    CAin = params['CAin'] # Inlet concentration of A [mol/m^3]
    CBin = params['CBin'] # Inlet concentration of B [mol/m^3]

    # State variables (y = [C_A, C_B])
    CA = y[0]             # Concentration of A [mol/m^3]
    CB = y[1]             # Concentration of B [mol/m^3]

    # Assumptions:
    # 1. Constant liquid volume V and density -> Volumetric flow rate F is constant.
    # 2. Perfect mixing -> Outlet concentration equals reactor concentration (C_A, C_B).
    # 3. Isothermal conditions -> Rate constant k is constant.
    # 4. Irreversible first-order reaction A -> B with stoichiometry 1:1.

    # Mass balance for species A: Accumulation = In - Out + Generation
    # d(C_A)/dt = (F/V)*(C_Ain - C_A) - k*C_A
    dCA_dt = (F / V) * (CAin - CA) - k * CA

    # Mass balance for species B: Accumulation = In - Out + Generation
    # d(C_B)/dt = (F/V)*(C_Bin - C_B) + k*C_A
    dCB_dt = (F / V) * (CBin - CB) + k * CA

    return [dCA_dt, dCB_dt]