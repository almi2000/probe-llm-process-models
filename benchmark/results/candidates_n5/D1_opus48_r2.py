def rhs(t, y, params):
    # State layout: y = [C_A[0..N-1], C_B[0..N-1]], all in mol/m^3.
    # First-order upwind (backward) FD for convection, with u>0 so the
    # upwind neighbour is the node upstream (lower index); node 0 uses the
    # inlet Dirichlet value as its upwind ghost neighbour.
    # Assumptions:
    #   - N is fixed at 20 cell-centered nodes (dz = L/N).
    #   - u >= 0 (flow strictly in +z), so backward differencing is stable/correct.
    #   - Isothermal, constant u, k; irreversible first-order A -> B.
    #   - Inlet concentrations CAin, CBin are constant in time (Dirichlet ghost).
    N = 20
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    dz = L / N

    # Unpack state
    C_A = y[0:N]
    C_B = y[N:2*N]

    # Allocate derivatives
    dCA = [0.0] * N
    dCB = [0.0] * N

    for i in range(N):
        # Upwind neighbour: inlet ghost value for node 0, else previous node.
        CA_up = CAin if i == 0 else C_A[i - 1]
        CB_up = CBin if i == 0 else C_B[i - 1]

        conv_A = u * (C_A[i] - CA_up) / dz   # u * dC_A/dz (backward diff)
        conv_B = u * (C_B[i] - CB_up) / dz   # u * dC_B/dz (backward diff)

        reac = k * C_A[i]

        dCA[i] = -conv_A - reac
        dCB[i] = -conv_B + reac

    return dCA + dCB
