def rhs(t, y, params):
    # State: y = [CA1, CB1, CA2, CB2] (mol/m^3)
    # Reactor 1 then reactor 2, species A then B.
    CA1, CB1, CA2, CB2 = y

    F0 = params['F0']   # fresh feed volumetric flow rate (m^3/s)
    R = params['R']      # recycle volumetric flow rate (m^3/s)
    V1 = params['V1']    # reactor 1 volume (m^3)
    V2 = params['V2']    # reactor 2 volume (m^3)
    k = params['k']       # first-order rate constant (1/s)
    CA0 = params['CA0']  # fresh feed concentration of A (mol/m^3)
    CB0 = params['CB0']  # fresh feed concentration of B (mol/m^3)

    # Assumptions:
    # - Constant liquid density => volumetric flows add linearly (no volume
    #   change on mixing or reaction), so the flow into reactor 1 is F0 + R,
    #   and by overall steady-state flow balance the flow leaving reactor 2
    #   (and reactor 1, since V1, V2 are constant) is also F0 + R. The
    #   recycle stream R and the net product stream (F0) are drawn from the
    #   same well-mixed reactor-2 outlet composition (CA2, CB2), so the
    #   recycle concentration equals the reactor-2 outlet concentration.
    # - Both reactors are perfectly mixed (CSTR), isothermal, constant
    #   volume (liquid level held constant, e.g. by overflow/level control).
    # - Reaction A -> B is irreversible, first order in A, occurs in the
    #   liquid phase in both reactors with the same rate constant k.
    # - The mixing point ahead of reactor 1 is a simple steady-state mixer
    #   (no holdup/dynamics of its own): fresh feed (F0, CA0, CB0) blends
    #   instantaneously with recycle (R, CA2, CB2).
    # - No side reactions, no volume/moles change due to reaction (rate
    #   expressed directly in concentration units), B is not consumed.

    F_in1 = F0 + R  # total flow into reactor 1 (m^3/s)

    # Mixing point: blend fresh feed and recycle (recycle takes reactor 2's
    # outlet composition since reactor 2 is perfectly mixed)
    CA_mix = (F0 * CA0 + R * CA2) / F_in1
    CB_mix = (F0 * CB0 + R * CB2) / F_in1

    # Flow leaving reactor 1 into reactor 2 equals flow entering reactor 1
    # (constant volume, constant density)
    F_12 = F_in1

    # Flow leaving reactor 2 (splits into recycle R and product F0) equals
    # flow entering reactor 2 (constant volume, constant density)
    F_out2 = F_12  # = F0 + R, consistent with R + F0 leaving

    r1 = k * CA1  # reaction rate of A in reactor 1 (mol/(m^3 s))
    r2 = k * CA2  # reaction rate of A in reactor 2 (mol/(m^3 s))

    dCA1_dt = (F_in1 * CA_mix - F_12 * CA1) / V1 - r1
    dCB1_dt = (F_in1 * CB_mix - F_12 * CB1) / V1 + r1

    dCA2_dt = (F_12 * CA1 - F_out2 * CA2) / V2 - r2
    dCB2_dt = (F_12 * CB1 - F_out2 * CB2) / V2 + r2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]
