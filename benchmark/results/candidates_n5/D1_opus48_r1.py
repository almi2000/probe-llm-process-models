def rhs(t, y, params):
    # First-order irreversible reaction A -> B in an isothermal PFR.
    # Spatial discretization: N cell-centered nodes, first-order upwind
    # (backward difference) for the convective term since flow is in +z (u>0).
    # State layout: y = [C_A[0..N-1], C_B[0..N-1]] in mol/m^3.
    # Assumptions:
    #  - N is fixed at 20 as specified in the task.
    #  - Flow velocity u is positive (u > 0), so upwind neighbour is node i-1.
    #  - dz = L/N (uniform grid).
    #  - The inlet acts as the upwind ghost value for node 0:
    #    C_A[-1] = CAin, C_B[-1] = CBin (Dirichlet inlet condition).
    #  - Reaction is first order with rate k*C_A; k, u, L are constant.
    N = 20

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dz = L / N

    # Split the state vector into the two species.
    CA = y[0:N]
    CB = y[N:2 * N]

    # Allocate derivative array (plain Python lists to avoid extra imports).
    dCA = [0.0] * N
    dCB = [0.0] * N

    for i in range(N):
        # Upwind (backward) neighbour: inlet ghost value at node 0.
        CA_up = CAin if i == 0 else CA[i - 1]
        CB_up = CBin if i == 0 else CB[i - 1]

        # Convective term: u * (C_i - C_{i-1}) / dz  (first-order upwind).
        convA = u * (CA[i] - CA_up) / dz
        convB = u * (CB[i] - CB_up) / dz

        # Reaction term: rate = k * C_A.
        reac = k * CA[i]

        dCA[i] = -convA - reac
        dCB[i] = -convB + reac

    # Concatenate in the required order: [dC_A/dt (0..N-1), dC_B/dt (0..N-1)].
    return dCA + dCB
