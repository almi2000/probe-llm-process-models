def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2], concentrations in mol/m^3
    CA1, CB1, CA2, CB2 = y

    F0 = params["F0"]   # fresh feed volumetric flow rate [m^3/s]
    R  = params["R"]    # recycle volumetric flow rate [m^3/s]
    V1 = params["V1"]   # reactor 1 liquid volume [m^3]
    V2 = params["V2"]   # reactor 2 liquid volume [m^3]
    k  = params["k"]    # first-order rate constant [1/s]
    CA0 = params["CA0"] # fresh feed concentration of A [mol/m^3]
    CB0 = params["CB0"] # fresh feed concentration of B [mol/m^3]

    # Assumptions:
    # - Constant liquid density and constant reactor volumes => volumetric
    #   flows are conserved at junctions (no volume change on reaction/mixing).
    # - Constant density: the flow leaving reactor 1 equals the combined feed
    #   into it. Fresh feed F0 mixes with recycle R, so the flow through
    #   reactor 1 and into reactor 2 is (F0 + R).
    # - The recycle R is drawn from reactor 2's outlet; product flow = F0.
    #   Total flow through reactor 2 is also (F0 + R) (in: F0+R, out: F0 product + R recycle).
    # - Perfectly mixed, isothermal: outlet concentration = tank concentration.
    # - Irreversible first-order reaction A -> B, rate r = k*CA (consumes A,
    #   produces B stoichiometrically 1:1).

    Fin = F0 + R  # volumetric flow through both reactors [m^3/s]

    # Mixed inlet concentrations to reactor 1 (fresh feed + recycle from reactor 2)
    CA_in1 = (F0 * CA0 + R * CA2) / Fin
    CB_in1 = (F0 * CB0 + R * CB2) / Fin

    # Reactor 1 balances
    dCA1 = (Fin * (CA_in1 - CA1)) / V1 - k * CA1
    dCB1 = (Fin * (CB_in1 - CB1)) / V1 + k * CA1

    # Reactor 2 balances (inlet is reactor 1 outlet)
    dCA2 = (Fin * (CA1 - CA2)) / V2 - k * CA2
    dCB2 = (Fin * (CB1 - CB2)) / V2 + k * CA2

    return [dCA1, dCB1, dCA2, dCB2]
