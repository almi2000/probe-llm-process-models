def rhs(t, y, params):
    """
    Two CSTRs in series with recycle; isothermal, constant density, first-order A->B.
    y = [CA1, CB1, CA2, CB2] (mol/m^3)
    """
    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    total_flow = F0 + R
    CA1_in = (F0 * CA0 + R * CA2) / total_flow
    CB1_in = (F0 * CB0 + R * CB2) / total_flow

    dCA1_dt = (total_flow / V1) * (CA1_in - CA1) - k * CA1
    dCB1_dt = (total_flow / V1) * (CB1_in - CB1) + k * CA1
    dCA2_dt = (total_flow / V2) * (CA1 - CA2) - k * CA2
    dCB2_dt = (total_flow / V2) * (CB1 - CB2) + k * CA2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
