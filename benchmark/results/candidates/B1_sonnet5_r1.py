def rhs(t, y, params):
    import math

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
    # - Constant liquid volume V (inflow volumetric rate = outflow volumetric rate = F).
    # - Perfect mixing: outlet stream properties equal in-tank properties (CA, CB, T).
    # - Constant density rho and heat capacity Cp for feed and reactor contents.
    # - Single irreversible first-order reaction A -> B, rate r = k(T)*CA.
    # - Arrhenius rate constant k(T) = k0*exp(-Ea/(R*T)), T in Kelvin, T > 0.
    # - dHr per mole of A reacted, negative for exothermic; heat released -dHr*r.
    # - Jacket duty UA*(Tc - T); coolant temperature Tc fixed boundary condition.

    k = k0 * math.exp(-Ea / (R * T))
    r = k * CA  # mol/(m^3 s)

    dCA_dt = (F / V) * (CAin - CA) - r
    dCB_dt = (F / V) * (CBin - CB) + r
    dT_dt = (F / V) * (Tin - T) + (-dHr) * r / (rho * Cp) + UA * (Tc - T) / (V * rho * Cp)

    return [dCA_dt, dCB_dt, dT_dt]
