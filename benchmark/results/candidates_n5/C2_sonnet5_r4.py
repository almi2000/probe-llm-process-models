def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2] (mol/m^3)
    # Assumptions:
    # - Constant liquid density => volumetric flows are conserved (no volume change on reaction),
    #   so total flow into/out of reactor 1 is (F0 + R), and same flow leaves reactor 1 into reactor 2
    #   and leaves reactor 2 (split into recycle R and product F0).
    # - Both reactors have constant liquid volume (V1, V2 constant, i.e. steady liquid holdup).
    # - Perfect mixing: each reactor's exit concentration equals its internal concentration.
    # - Isothermal, single irreversible first-order reaction A -> B with rate r = k*CA (per reactor).
    # - Recycle stream composition equals reactor 2 outlet composition (CA2, CB2), no separation.
    # - Mixing point ahead of reactor 1 combines fresh feed (F0, CA0, CB0) and recycle (R, CA2, CB2)
    #   instantaneously (no holdup at the mixing point).
    # - No mass transfer/side reactions other than A -> B; B is not consumed.

    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    Fin1 = F0 + R  # total flow entering reactor 1 (and leaving it into reactor 2)

    # Mixing point: combine fresh feed and recycle before reactor 1
    CA_mix = (F0 * CA0 + R * CA2) / Fin1
    CB_mix = (F0 * CB0 + R * CB2) / Fin1

    # Reactor 1 (CSTR) mole balances
    rA1 = k * CA1
    dCA1_dt = (Fin1 * (CA_mix - CA1)) / V1 - rA1
    dCB1_dt = (Fin1 * (CB_mix - CB1)) / V1 + rA1

    # Reactor 2 (CSTR) mole balances; inflow = reactor 1 outlet at flow Fin1
    rA2 = k * CA2
    dCA2_dt = (Fin1 * (CA1 - CA2)) / V2 - rA2
    dCB2_dt = (Fin1 * (CB1 - CB2)) / V2 + rA2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
