def rhs(t, y, params):
    # State vector: y = [C_A, C_B, T]
    CA, CB, T = y

    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']

    # Assumptions:
    # - Constant liquid volume V (inflow volumetric rate = outflow volumetric rate = F)
    # - Perfect mixing: outlet stream properties equal reactor internal state (CA, CB, T)
    # - Single irreversible first-order reaction A -> B, rate r = k(T) * CA (mol/(m^3 s))
    # - Arrhenius rate constant k(T) = k0 * exp(-Ea / (R*T)), T in Kelvin (must stay > 0)
    # - Constant density rho and heat capacity Cp for the liquid (feed and reactor contents)
    # - Energy balance uses a single lumped heat capacity rho*Cp*V for the reactor contents
    # - Heat generation rate = -dHr * r * V (dHr negative for exothermic reaction releases heat)
    # - Jacket cooling follows Q_cool = UA * (T - Tc), removing heat when T > Tc
    # - No heat losses other than through the jacket; no work terms; no phase change
    # - Feed enthalpy reference such that sensible heat term is rho*Cp*F*(Tin - T)

    k = k0 * math.exp(-Ea / (R * T))
    r = k * CA  # reaction rate, mol/(m^3 s)

    dCA_dt = (F / V) * (CAin - CA) - r
    dCB_dt = (F / V) * (CBin - CB) + r

    dT_dt = (F / V) * (Tin - T) \
            + (-dHr) * r / (rho * Cp) \
            - UA * (T - Tc) / (rho * Cp * V)

    return [dCA_dt, dCB_dt, dT_dt]
