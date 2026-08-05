def rhs(t, y, params):
    # State: y = [C_A, C_B, T]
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
    # - Perfectly mixed CSTR, constant volume V, constant volumetric flow F in/out.
    # - Constant liquid density rho and heat capacity Cp (no dependence on
    #   composition or temperature); rho and Cp apply to both feed and reactor content.
    # - Single irreversible first-order reaction A -> B, rate r = k(T) * C_A,
    #   with Arrhenius rate constant k(T) = k0 * exp(-Ea/(R*T)).
    # - Reaction enthalpy dHr is defined per mole of A reacted (negative for
    #   exothermic reaction); heat release rate = -dHr * r * V.
    # - Jacket heat removal modeled as UA * (T - Tc) (positive when reactor
    #   is hotter than coolant), i.e. Q_removed = UA * (T - Tc).
    # - No volume change on reaction/mixing; no phase change; no heat of
    #   mixing; negligible heat losses other than through the jacket.
    # - T assumed strictly positive (Arrhenius term well-defined).

    k = k0 * math.exp(-Ea / (R * T))
    r = k * CA  # mol/(m^3 s), rate of consumption of A

    dCA_dt = (F / V) * (CAin - CA) - r
    dCB_dt = (F / V) * (CBin - CB) + r
    dT_dt = (F / V) * (Tin - T) + (-dHr * r) / (rho * Cp) - (UA * (T - Tc)) / (V * rho * Cp)

    return [dCA_dt, dCB_dt, dT_dt]
