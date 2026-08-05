def rhs(t, y, params):
    # Unpack state: reactor 1 then reactor 2 (mol/m^3)
    CA1, CB1, CA2, CB2 = y

    # Parameters (SI units)
    F0  = params['F0']    # fresh feed volumetric flow rate, m^3/s
    R   = params['R']     # recycle volumetric flow rate, m^3/s
    V1  = params['V1']    # reactor 1 liquid volume, m^3
    V2  = params['V2']    # reactor 2 liquid volume, m^3
    k   = params['k']     # first-order rate constant, 1/s
    CA0 = params['CA0']   # fresh feed concentration of A, mol/m^3
    CB0 = params['CB0']   # fresh feed concentration of B, mol/m^3

    # Assumptions:
    # - Constant liquid density and constant reactor volumes (V1, V2 fixed) =>
    #   volumetric flows are conserved at every junction (no volume change on mixing/reaction).
    # - Steady overall mass balance: fresh feed F0 in => product draw = F0 out of reactor 2.
    #   The flow through reactor 1 is F0 + R (fresh feed + recycle), which also passes
    #   through reactor 2. Recycle R is split off reactor 2's outlet; product = F0.
    # - The recycle stream has reactor 2's outlet composition (CA2, CB2).
    # - Both reactors perfectly mixed and isothermal; reaction A -> B, first order in A,
    #   rate = k*CA in each reactor. B is produced at the same molar rate A is consumed.
    # - Mixing point (algebraic, no holdup): the combined stream entering reactor 1 has
    #   flow F1 = F0 + R and concentration = (F0*Cfeed + R*C2)/(F0 + R).

    F1 = F0 + R  # flow into (and out of) reactor 1, and through reactor 2

    # Mixed inlet concentrations to reactor 1 (feed blended with recycle)
    CA_in1 = (F0 * CA0 + R * CA2) / F1
    CB_in1 = (F0 * CB0 + R * CB2) / F1

    # Reactor 1 balances (inflow F1 in, outflow F1 out)
    dCA1 = (F1 * (CA_in1 - CA1)) / V1 - k * CA1
    dCB1 = (F1 * (CB_in1 - CB1)) / V1 + k * CA1

    # Reactor 2 balances (inflow = reactor 1 outlet at flow F1, outflow F1 out)
    dCA2 = (F1 * (CA1 - CA2)) / V2 - k * CA2
    dCB2 = (F1 * (CB1 - CB2)) / V2 + k * CA2

    return [dCA1, dCB1, dCA2, dCB2]
