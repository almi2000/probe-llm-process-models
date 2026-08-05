def rhs(t, y, params):
    # Assumptions:
    # - Perfectly mixed, isothermal CSTRs, constant liquid density and constant
    #   volumes V1, V2 (so volumetric outflow of each reactor equals its total
    #   volumetric inflow; no volume change on reaction).
    # - Fresh feed F0 (with CA0, CB0) mixes with recycle stream R (flow and
    #   concentrations taken from reactor 2's outlet, CA2, CB2) at the mixing
    #   point ahead of reactor 1. Mixing is instantaneous and volume-additive.
    # - Flow into reactor 1 = F0 + R, with mixed-in concentrations from the
    #   simple flow-weighted average of fresh feed and recycle stream.
    # - Flow out of reactor 1 = flow into reactor 1 = F0 + R (steady constant
    #   volume V1), and reactor 1 outlet composition = CA1, CB1 (perfectly mixed).
    # - Flow into/out of reactor 2 = F0 + R as well (constant volume V2),
    #   reactor 2 outlet composition = CA2, CB2 (perfectly mixed), which is
    #   split into recycle R (back to mixing point) and product (F0 out),
    #   both streams having identical composition CA2, CB2 (simple stream split).
    # - Reaction A -> B is irreversible, first order in A, rate = k*CA,
    #   occurring in both reactors' liquid volumes; B is produced at the same
    #   molar rate A is consumed (1:1 stoichiometry); no reaction of B.
    # - k is a rate constant (1/s) applying identically in both reactors
    #   (same temperature in both, per "isothermal" flowsheet assumption).

    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    Fin1 = F0 + R  # total flow entering reactor 1 (fresh feed + recycle)

    # Mixing point ahead of reactor 1: flow-weighted average of fresh feed
    # (CA0, CB0) and recycle stream (composition = reactor 2 outlet, CA2, CB2)
    CA_mix = (F0 * CA0 + R * CA2) / Fin1
    CB_mix = (F0 * CB0 + R * CB2) / Fin1

    # Reactor 1 mole balances (constant volume, perfectly mixed CSTR)
    rA1 = k * CA1
    dCA1_dt = (Fin1 * (CA_mix - CA1)) / V1 - rA1
    dCB1_dt = (Fin1 * (CB_mix - CB1)) / V1 + rA1

    # Reactor 2 mole balances; inflow is reactor 1 outlet at flow Fin1,
    # outflow (product + recycle) also at Fin1 since V2 is constant
    rA2 = k * CA2
    dCA2_dt = (Fin1 * (CA1 - CA2)) / V2 - rA2
    dCB2_dt = (Fin1 * (CB1 - CB2)) / V2 + rA2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
