import numpy as np

def rhs(t, y, params):
    # --- Parameters and constants ---
    u = params['u']      # Interstitial velocity (m/s)
    L = params['L']      # Reactor length (m)
    k = params['k']      # Reaction rate constant (1/s)
    CAin = params['CAin'] # Inlet concentration of A (mol/m^3)
    CBin = params['CBin'] # Inlet concentration of B (mol/m^3)

    N = 20               # Number of spatial nodes (fixed as per problem statement)
    dz = L / N           # Spatial step size (m)

    # --- Deconstruct state vector y ---
    # y is ordered as [C_A_0, ..., C_A_{N-1}, C_B_0, ..., C_B_{N-1}]
    C_A_vec = y[:N]
    C_B_vec = y[N:]

    # --- Initialize time derivatives ---
    dC_A_dt_vec = np.zeros(N)
    dC_B_dt_vec = np.zeros(N)

    # --- Assumptions ---
    # 1. Spatial discretization uses N=20 cell-centered nodes.
    # 2. The convective term dC/dz is approximated by a first-order upwind (backward) finite difference: (C_i - C_{i-1})/dz.
    # 3. For the first node (i=0), the upwind neighbor C_{i-1} is taken as the inlet concentration (CAin or CBin).
    # 4. Reaction rate is evaluated at the current node's concentration.

    # --- Calculate time derivatives for each node ---
    for i in range(N):
        # Determine the upwind neighbor concentration for C_A
        # For node 0, the upwind neighbor is the inlet concentration CAin.
        # For subsequent nodes, the upwind neighbor is the concentration at the previous node.
        if i == 0:
            C_A_upwind = CAin
        else:
            C_A_upwind = C_A_vec[i-1]

        # Determine the upwind neighbor concentration for C_B
        # Similar logic as for C_A, using CBin for node 0.
        if i == 0:
            C_B_upwind = CBin
        else:
            C_B_upwind = C_B_vec[i-1]

        # Governing PDE for Species A: dC_A/dt = -u*dC_A/dz - k*C_A
        # dC_A/dz is approximated by (C_A_vec[i] - C_A_upwind) / dz
        dC_A_dt_vec[i] = -u * (C_A_vec[i] - C_A_upwind) / dz - k * C_A_vec[i]

        # Governing PDE for Species B: dC_B/dt = -u*dC_B/dz + k*C_A
        # dC_B/dz is approximated by (C_B_vec[i] - C_B_upwind) / dz
        # The reaction term uses C_A at the current node i.
        dC_B_dt_vec[i] = -u * (C_B_vec[i] - C_B_upwind) / dz + k * C_A_vec[i]

    # --- Combine all derivatives into a single vector for solve_ivp ---
    # The output vector must match the input state vector's order.
    dydt = np.concatenate((dC_A_dt_vec, dC_B_dt_vec))

    return dydt