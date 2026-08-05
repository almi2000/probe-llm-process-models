def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2], concentrations (mol/m^3) in reactor 1 then 2.
    # Assumptions:
    #  - Constant liquid density and constant reactor volumes V1, V2 -> volumetric
    #    flows are conserved at mixing and splitting (no volume change on reaction/mixing).
    #  - Fresh feed F0 mixes with recycle R; feed to reactor 1 has flow (F0 + R).
    #  - By overall steady volumetric balance, reactor 1 out = F0 + R, reactor 2 out = F0 + R.
    #    Of reactor 2's outlet, R is recycled and F0 leaves as product.
    #  - Perfectly mixed, isothermal CSTRs: outlet concentration = tank concentration.
    #  - Irreversible first-order reaction A -> B, rate r = k*CA (mol/m^3/s), consuming A,
    #    producing B stoichiometrically 1:1. B is inert otherwise.
    #  - Recycle carries reactor 2 concentrations (CA2, CB2).
    CA1, CB1, CA2, CB2 = y
    F0 = params['F0']
    R  = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k  = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    F1 = F0 + R  # volumetric flow into reactor 1 (fresh feed + recycle)

    # Mixing point: flow-weighted inlet concentration to reactor 1.
    CA_in1 = (F0 * CA0 + R * CA2) / F1
    CB_in1 = (F0 * CB0 + R * CB2) / F1

    # Reactor 1 (volume V1), inflow F1 = outflow F1.
    dCA1 = (F1 * (CA_in1 - CA1)) / V1 - k * CA1
    dCB1 = (F1 * (CB_in1 - CB1)) / V1 + k * CA1

    # Reactor 2 (volume V2), inflow = reactor 1 outlet at flow F1 = outflow F1.
    dCA2 = (F1 * (CA1 - CA2)) / V2 - k * CA2
    dCB2 = (F1 * (CB1 - CB2)) / V2 + k * CA2

    return [dCA1, dCB1, dCA2, dCB2]
