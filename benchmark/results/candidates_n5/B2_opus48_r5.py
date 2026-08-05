def rhs(t, y, params):
    # State: y = [C_A, C_B, V] with C in mol/m^3, V in m^3.
    # Assumptions:
    #  - Perfectly mixed, isothermal, constant liquid density (=> volumes additive,
    #    so accumulation of total liquid volume dV/dt = Fin, no outflow).
    #  - Irreversible first-order reaction A -> B, rate r = k*C_A (mol/(m^3 s)),
    #    consuming A and producing B stoichiometrically 1:1.
    #  - Feed enters with constant volumetric flow Fin and inlet concs CAin, CBin.
    #  - Concentrations are per unit liquid volume; species balance on moles n_i = C_i*V:
    #      d(n_A)/dt = Fin*CAin - k*C_A*V
    #      d(n_B)/dt = Fin*CBin + k*C_A*V
    #    with dV/dt = Fin. Differentiating C_i = n_i/V gives the expressions below.
    C_A, C_B, V = y
    Fin  = params['Fin']
    k    = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dV = Fin  # constant-density, feed-only, no outflow

    # dC_i/dt = (1/V) * [ d(n_i)/dt - C_i * dV/dt ]
    dC_A = (Fin * (CAin - C_A)) / V - k * C_A
    dC_B = (Fin * (CBin - C_B)) / V + k * C_A

    return [dC_A, dC_B, dV]
