def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2], reactor 1 then reactor 2 (mol/m^3)
    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']    # fresh feed volumetric flow rate (m^3/s)
    R  = params['R']     # recycle volumetric flow rate (m^3/s)
    V1 = params['V1']    # reactor 1 liquid volume (m^3)
    V2 = params['V2']    # reactor 2 liquid volume (m^3)
    k  = params['k']     # first-order rate constant (1/s)
    CA0 = params['CA0']  # fresh feed concentration of A (mol/m^3)
    CB0 = params['CB0']  # fresh feed concentration of B (mol/m^3)

    # Assumptions:
    # - Constant liquid density and constant reactor volumes => volumetric flows
    #   are conserved at every junction (incompressible, no volume change of reaction).
    # - By overall mass balance, the product draw-off flow = F0, and the flow
    #   through both reactors = F0 + R (fresh feed plus recycle).
    # - Recycle stream R is drawn from reactor 2's outlet, so its composition is
    #   the reactor 2 contents (CA2, CB2), consistent with perfect mixing.
    # - Both reactors perfectly mixed (outlet conc = tank conc) and isothermal;
    #   k is constant. A -> B is first order in A; each mole of A consumed
    #   produces one mole of B.

    Fin = F0 + R  # flow entering reactor 1 (and passing through both reactors)

    # Mixing point (feed + recycle) concentrations entering reactor 1:
    CA_in1 = (F0 * CA0 + R * CA2) / Fin
    CB_in1 = (F0 * CB0 + R * CB2) / Fin

    # Reactor 1 balances (inflow Fin, outflow Fin):
    dCA1 = (Fin * (CA_in1 - CA1)) / V1 - k * CA1
    dCB1 = (Fin * (CB_in1 - CB1)) / V1 + k * CA1

    # Reactor 2 balances (inflow Fin from reactor 1, outflow Fin):
    dCA2 = (Fin * (CA1 - CA2)) / V2 - k * CA2
    dCB2 = (Fin * (CB1 - CB2)) / V2 + k * CA2

    return [dCA1, dCB1, dCA2, dCB2]
