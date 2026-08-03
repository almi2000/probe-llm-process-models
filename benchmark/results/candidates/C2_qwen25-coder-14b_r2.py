def rhs(t, y, params):
    # Unpack parameters
    F0 = params['F0']  # Volumetric flow rate of fresh feed (m^3/s)
    R = params['R']    # Volumetric flow rate of recycle stream (m^3/s)
    V1 = params['V1']  # Volume of reactor 1 (m^3)
    V2 = params['V2']  # Volume of reactor 2 (m^3)
    k = params['k']    # Rate constant for reaction A -> B (1/s)
    CA0 = params['CA0']  # Inlet concentration of species A in fresh feed (mol/m^3)
    CB0 = params['CB0']  # Inlet concentration of species B in fresh feed (mol/m^3)

    # Unpack state vector
    CA1, CB1, CA2, CB2 = y

    # Assumptions:
    # 1. The liquid density is constant.
    # 2. Both reactors are perfectly mixed and isothermal.
    # 3. The reaction A -> B is first-order with rate constant k.
    # 4. No other reactions or species are present.

    # Calculate the flow rates
    F1 = F0 + R  # Flow rate into reactor 1 (m^3/s)
    F2 = F1      # Flow rate into reactor 2 (m^3/s)

    # Material balances for reactor 1
    dCA1_dt = -(F1 / V1) * CA1 + (F0 / V1) * CA0 - k * CA1
    dCB1_dt = -(F1 / V1) * CB1 + (F0 / V1) * CB0 + k * CA1

    # Material balances for reactor 2
    dCA2_dt = -(F2 / V2) * CA2 + (F1 / V2) * CA1 - k * CA2
    dCB2_dt = -(F2 / V2) * CB2 + (F1 / V2) * CB1 + k * CA2

    # Return the derivatives as a list
    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]