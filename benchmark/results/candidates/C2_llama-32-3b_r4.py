def rhs(t, y, params):
    # Constants and parameters
    F0, R, V1, V2, k, CA0, CB0 = params['F0'], params['R'], params['V1'], params['V2'], params['k'], params['CA0'], params['CB0']
    
    # Inlet concentrations of A and B at reactor 1
    CA1_in = CA0 * (F0 / V1)
    CB1_in = CB0 * (F0 / V1)

    # Outlet flow rates from reactors 1 and 2
    F1_out = R + F0
    F2_out = R

    # Reactor 1: Perfectly mixed, isothermal CSTR with first-order reaction A -> B
    CA1_out = (CA1_in - k * V1 * y[0]) / (F1_out / V1)
    CB1_out = (CB1_in + k * V1 * y[0]) / (F1_out / V1)

    # Reactor 2: Perfectly mixed, isothermal CSTR with first-order reaction A -> B
    CA2_in = CA1_out * (R / V2)
    CB2_in = CB1_out * (R / V2)
    CA2_out = (CA2_in - k * V2 * y[2]) / (F2_out / V2)
    CB2_out = (CB2_in + k * V2 * y[2]) / (F2_out / V2)

    # Update state vector
    return [y[0] - CA1_out, 
            y[1] - CB1_out, 
            y[2] - CA2_out, 
            y[3] - CB2_out]