def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2] (mol/m^3), reactor 1 then reactor 2.
    #
    # Assumptions:
    # - Constant liquid density => volumetric flows add linearly, no volume change on mixing/reaction.
    # - Steady-state (constant) volumes V1, V2; perfectly mixed, isothermal CSTRs.
    # - Reaction A -> B, irreversible, first order in A, rate = k*CA (same k, same T in both reactors).
    # - Recycle stream is drawn from reactor 2's outlet (concentration CA2, CB2) at flow rate R
    #   and mixed with fresh feed (F0, CA0, CB0) before entering reactor 1.
    # - Overall flow balance: stream entering reactor 1 has flow rate (F0 + R).
    #   Since total volumetric flow is conserved through each reactor (constant density,
    #   no accumulation of total volume), the flow leaving reactor 1 into reactor 2 is
    #   also (F0 + R), and the flow leaving reactor 2 (split into recycle R and product
    #   F0) is also (F0 + R) = R + (F0), consistent with overall mass balance.
    # - No reaction volume change, no separate purge stream (recycle + product = reactor 2 outlet).
    # - B is inert with respect to further reaction (only produced from A).

    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    Fin1 = F0 + R  # total flow into reactor 1 (fresh feed + recycle)

    # Mixing point ahead of reactor 1: combine fresh feed (F0, CA0, CB0)
    # with recycle stream (R, CA2, CB2) drawn from reactor 2 outlet.
    CA_mix = (F0 * CA0 + R * CA2) / Fin1
    CB_mix = (F0 * CB0 + R * CB2) / Fin1

    # Reactor 1 mole balances (CSTR, first-order consumption of A, production of B)
    rA1 = k * CA1
    dCA1_dt = (Fin1 * (CA_mix - CA1)) / V1 - rA1
    dCB1_dt = (Fin1 * (CB_mix - CB1)) / V1 + rA1

    # Flow from reactor 1 to reactor 2 equals Fin1 (F0 + R), no accumulation of total flow
    Fin2 = Fin1

    # Reactor 2 mole balances
    rA2 = k * CA2
    dCA2_dt = (Fin2 * (CA1 - CA2)) / V2 - rA2
    dCB2_dt = (Fin2 * (CB1 - CB2)) / V2 + rA2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
