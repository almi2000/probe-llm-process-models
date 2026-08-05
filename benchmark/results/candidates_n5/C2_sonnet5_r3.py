def rhs(t, y, params):
    # State vector: y = [CA1, CB1, CA2, CB2]
    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    # Assumptions:
    # - Constant liquid density: volumetric flows add linearly, no volume
    #   change on reaction/mixing, so V1 and V2 stay constant.
    # - Perfect mixing in both CSTRs -> outlet concentration = tank
    #   (reactor) concentration.
    # - Recycle stream is drawn from reactor 2 outlet (concentrations
    #   CA2, CB2) and mixed with fresh feed (F0, CA0, CB0) before
    #   entering reactor 1 (simple mixing point, no accumulation there).
    # - Total flow entering reactor 1 = F0 + R (steady-state overall
    #   mass balance: flow leaving reactor 2 = F0 + R, split into
    #   recycle R and product F0).
    # - Reaction A -> B is irreversible, first-order in CA, rate = k*CA,
    #   occurring in both reactors; B is produced at the same molar rate
    #   A is consumed (1:1 stoichiometry).
    # - Isothermal operation: k is constant (no temperature dependence).

    F1_in = F0 + R  # total inflow to reactor 1 (fresh feed + recycle)

    # Mixing point inlet concentrations to reactor 1 (flow-weighted average)
    CA_in1 = (F0 * CA0 + R * CA2) / F1_in
    CB_in1 = (F0 * CB0 + R * CB2) / F1_in

    # Reactor 1 mole balances
    rA1 = k * CA1
    dCA1_dt = (F1_in * (CA_in1 - CA1)) / V1 - rA1
    dCB1_dt = (F1_in * (CB_in1 - CB1)) / V1 + rA1

    # Reactor 2 receives reactor 1's outlet flow (F1_in, since no
    # accumulation/split occurs between reactor 1 and reactor 2)
    F2_in = F1_in
    rA2 = k * CA2
    dCA2_dt = (F2_in * (CA1 - CA2)) / V2 - rA2
    dCB2_dt = (F2_in * (CB1 - CB2)) / V2 + rA2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
