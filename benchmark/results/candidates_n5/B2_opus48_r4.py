def rhs(t, y, params):
    # State: y = [C_A, C_B, V] with concentrations in mol/m^3 and volume in m^3.
    # Assumptions:
    #  - Perfectly mixed, isothermal, constant liquid density (volumes additive,
    #    so accumulation of volume dV/dt = Fin, no outflow).
    #  - Irreversible first-order reaction A -> B: rate r = k * C_A (mol/(m^3 s)),
    #    consuming A and producing B stoichiometrically 1:1.
    #  - Species balance: d(C_i * V)/dt = Fin*C_i_in + (generation)*V.
    #    Expanding and using dV/dt = Fin gives the concentration ODEs below,
    #    where the inlet term appears as (Fin/V)*(C_i_in - C_i) (dilution effect).
    C_A, C_B, V = y

    Fin  = params['Fin']    # feed volumetric flow rate [m^3/s]
    k    = params['k']      # first-order rate constant [1/s]
    CAin = params['CAin']   # inlet concentration of A [mol/m^3]
    CBin = params['CBin']   # inlet concentration of B [mol/m^3]

    r = k * C_A             # reaction rate [mol/(m^3 s)]

    dV_dt  = Fin
    dCA_dt = (Fin / V) * (CAin - C_A) - r
    dCB_dt = (Fin / V) * (CBin - C_B) + r

    return [dCA_dt, dCB_dt, dV_dt]
