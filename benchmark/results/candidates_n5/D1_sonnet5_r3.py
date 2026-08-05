def rhs(t, y, params):
    import numpy as np

    # Assumptions:
    # 1. N = 20 equal cell-centered nodes spanning [0, L], dz = L/N.
    # 2. State vector: y[0:N] = C_A at nodes 0..N-1, y[N:2N] = C_B at nodes 0..N-1.
    # 3. First-order upwind (backward) differencing for convection, since flow is
    #    in +z direction: dC/dz|_i ~= (C_i - C_{i-1})/dz.
    # 4. Node 0's upstream neighbour is the inlet boundary value (Dirichlet BC):
    #    C_A[-1] = CAin, C_B[-1] = CBin (ghost cell at the inlet face).
    # 5. Reaction is first-order irreversible: A -> B, rate = k*C_A, consuming A
    #    and producing B at the same molar rate (no volume change, isothermal,
    #    constant u).
    # 6. Outlet (node N-1) uses the same upwind scheme referencing node N-2;
    #    no special outlet boundary condition is needed for upwind convection.
    # 7. u, k, dz assumed constant in time and space (SI units).

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    N = len(y) // 2
    dz = L / N

    CA = y[0:N]
    CB = y[N:2 * N]

    dCA_dt = np.empty(N)
    dCB_dt = np.empty(N)

    # Node 0: upwind neighbour is the inlet boundary value
    dCA_dt[0] = -u * (CA[0] - CAin) / dz - k * CA[0]
    dCB_dt[0] = -u * (CB[0] - CBin) / dz + k * CA[0]

    # Interior/outlet nodes: upwind neighbour is the previous node
    dCA_dt[1:N] = -u * (CA[1:N] - CA[0:N - 1]) / dz - k * CA[1:N]
    dCB_dt[1:N] = -u * (CB[1:N] - CB[0:N - 1]) / dz + k * CA[1:N]

    return np.concatenate([dCA_dt, dCB_dt])
