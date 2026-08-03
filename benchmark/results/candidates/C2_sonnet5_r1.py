def rhs(t, y, params):
    # Assumptions:
    # - Constant liquid density -> volumetric flows add/subtract linearly.
    # - V1, V2 constant -> Q1 = F0+R through reactor 1; Q2 = Q1 through reactor 2;
    #   product stream = Q2 - R = F0.
    # - Perfect mixing: reactor outlet concentration equals bulk concentration.
    # - Recycle drawn from reactor 2 outlet: recycle concentrations equal CA2, CB2.
    # - Single irreversible first-order reaction A -> B, rate = k*CA in each reactor.
    # - Isothermal (k constant); mixing point has negligible holdup.

    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']
    R = params['R']
    V1 = params['V1']
    V2 = params['V2']
    k = params['k']
    CA0 = params['CA0']
    CB0 = params['CB0']

    Q1 = F0 + R
    Q2 = Q1

    CA1_in = (F0 * CA0 + R * CA2) / Q1
    CB1_in = (F0 * CB0 + R * CB2) / Q1

    rate1 = k * CA1
    rate2 = k * CA2

    dCA1_dt = (Q1 * (CA1_in - CA1)) / V1 - rate1
    dCB1_dt = (Q1 * (CB1_in - CB1)) / V1 + rate1
    dCA2_dt = (Q2 * (CA1 - CA2)) / V2 - rate2
    dCB2_dt = (Q2 * (CB1 - CB2)) / V2 + rate2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
