def rhs(t, y, params):
    """
    Two CSTRs in series with recycle. y = [CA1, CB1, CA2, CB2].
    Assumptions: perfect mixing, constant volume/density, isothermal, first-order A->B,
    recycle composition = reactor 2 outlet.
    """
    CA1, CB1, CA2, CB2 = y
    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    F_in1 = F0 + R
    CA_in1 = (F0 * CA0 + R * CA2) / F_in1
    CB_in1 = (F0 * CB0 + R * CB2) / F_in1

    dCA1_dt = (F_in1 / V1) * (CA_in1 - CA1) - k * CA1
    dCB1_dt = (F_in1 / V1) * (CB_in1 - CB1) + k * CA1
    dCA2_dt = (F_in1 / V2) * (CA1 - CA2) - k * CA2
    dCB2_dt = (F_in1 / V2) * (CB1 - CB2) + k * CA2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
