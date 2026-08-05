def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2], concentrations (mol/m^3) in reactor 1 then 2.
    #
    # Assumptions:
    #  - Constant liquid density and constant reactor volumes V1, V2 => volumetric
    #    flows are conserved at every junction (no volume change on mixing/reaction).
    #  - Steady-state (algebraic) treatment of the flow network for the flow rates:
    #    the mixing point receives fresh feed F0 and recycle R, so the feed to
    #    reactor 1 is F1 = F0 + R. With constant volumes, the outflow of reactor 1
    #    equals its inflow (F1), and the outflow of reactor 2 also equals F1 = F0 + R.
    #    Of reactor 2's outlet, R is recycled and the remaining F0 leaves as product.
    #    (Overall mass balance: what enters fresh, F0, must leave as product, F0.)
    #  - Perfectly mixed, isothermal CSTRs: outlet concentration = tank concentration.
    #  - Irreversible first-order reaction A -> B, rate r = k * CA (mol/m^3/s);
    #    each mole of A consumed produces one mole of B (equal stoichiometry).
    #  - k is a first-order rate constant in 1/s; all quantities in SI units.
    #
    CA1, CB1, CA2, CB2 = y
    F0 = params['F0']
    R  = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k  = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    # Flow into reactor 1 (fresh feed + recycle)
    F1 = F0 + R  # = flow through both reactors (constant density, constant volumes)

    # Mixed inlet concentrations to reactor 1 (fresh feed mixed with recycle from R2)
    CA_in1 = (F0 * CA0 + R * CA2) / F1
    CB_in1 = (F0 * CB0 + R * CB2) / F1

    # Reactor 1 balances
    dCA1 = (F1 * (CA_in1 - CA1)) / V1 - k * CA1
    dCB1 = (F1 * (CB_in1 - CB1)) / V1 + k * CA1

    # Reactor 2 balances (inlet = reactor 1 outlet, flow F1)
    dCA2 = (F1 * (CA1 - CA2)) / V2 - k * CA2
    dCB2 = (F1 * (CB1 - CB2)) / V2 + k * CA2

    return [dCA1, dCB1, dCA2, dCB2]
