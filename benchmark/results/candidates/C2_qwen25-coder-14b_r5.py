def rhs(t, y, params):
    # Unpack parameters from the dictionary
    F0 = params['F0']  # Volumetric flow rate of feed (m^3/s)
    R = params['R']    # Volumetric flow rate of recycle stream (m^3/s)
    V1 = params['V1']  # Volume of reactor 1 (m^3)
    V2 = params['V2']  # Volume of reactor 2 (m^3)
    k = params['k']    # Rate constant for reaction A -> B (1/s)
    CA0 = params['CA0']  # Inlet concentration of species A in feed (mol/m^3)
    CB0 = params['CB0']  # Inlet concentration of species B in feed (mol/m^3)

    # Unpack state vector y
    CA1, CB1, CA2, CB2 = y

    # Calculate the flow rate to reactor 1 (feed + recycle)
    F1 = F0 + R

    # Material balance equations for Reactor 1
    dCA1_dt = (-k * CA1) * V1 / F1  # Rate of change of concentration of A in Reactor 1
    dCB1_dt = (k * CA1) * V1 / F1   # Rate of change of concentration of B in Reactor 1

    # Material balance equations for Reactor 2
    dCA2_dt = (-k * CA2) * V2 / (F0 + R)  # Rate of change of concentration of A in Reactor 2
    dCB2_dt = (k * CA2) * V2 / (F0 + R)   # Rate of change of concentration of B in Reactor 2

    return [dCA1_dt, dCB1_dt, dCA2_dt, dCB2_dt]