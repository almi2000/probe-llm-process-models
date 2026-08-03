def rhs(t, y, params):
    CA1, CB1, CA2, CB2 = y

    F0  = params['F0']    # fresh feed volumetric flow [m^3/s]
    R   = params['R']     # recycle volumetric flow [m^3/s]
    V1  = params['V1']    # reactor 1 liquid volume [m^3]
    V2  = params['V2']    # reactor 2 liquid volume [m^3]
    k   = params['k']     # first-order rate constant [1/s]
    CA0 = params['CA0']   # fresh feed conc. of A [mol/m^3]
    CB0 = params['CB0']   # fresh feed conc. of B [mol/m^3]

    # Assumptions:
    # - Perfectly mixed, isothermal, constant volume/density -> flow conserved at nodes.
    # - Mixing point: F0 + R enter reactor 1, so flow through both reactors is F = F0 + R;
    #   product draw = (F0 + R) - R = F0.
    # - First-order A -> B (rate = k*CA), equal k in both reactors.
    # - Recycle carries reactor-2 composition (CA2, CB2), no transport delay.

    F = F0 + R

    dCA1 = (F0 * CA0 + R * CA2 - F * CA1) / V1 - k * CA1
    dCB1 = (F0 * CB0 + R * CB2 - F * CB1) / V1 + k * CA1
    dCA2 = F * (CA1 - CA2) / V2 - k * CA2
    dCB2 = F * (CB1 - CB2) / V2 + k * CA2

    return [dCA1, dCB1, dCA2, dCB2]
