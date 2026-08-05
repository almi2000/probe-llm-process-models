def rhs(t, y, params):
    # y = [C_A, C_B, T]
    # Assumptions:
    # - Ideal, perfectly mixed CSTR with constant liquid volume V (F_in = F_out = F).
    # - Constant density rho and heat capacity Cp for the reacting liquid (feed and reactor content).
    # - Single irreversible first-order reaction A -> B, rate r = k(T)*C_A (per unit volume),
    #   consuming A and producing B at the same molar rate (1:1 stoichiometry).
    # - Arrhenius rate constant k(T) = k0 * exp(-Ea/(R*T)), with T in Kelvin.
    # - dHr is the reaction enthalpy per mole of A reacted (negative for exothermic reaction),
    #   so the heat generation term is -dHr * r (positive when exothermic).
    # - Jacket cooling modeled as Q = UA * (Tc - T), added directly to the reactor energy balance.
    # - No heat losses other than through the jacket; no work terms; no volume change on reaction.
    # - All physical properties (rho, Cp) are uniform and evaluated at reactor conditions.

    C_A, C_B, T = y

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

    k = k0 * np.exp(-Ea / (R * T))
    r = k * C_A  # mol/(m^3 s)

    dCA_dt = (F / V) * (CAin - C_A) - r
    dCB_dt = (F / V) * (CBin - C_B) + r

    dT_dt = (F / V) * (Tin - T) + (-dHr * r) / (rho * Cp) + (UA * (Tc - T)) / (rho * Cp * V)

    return [dCA_dt, dCB_dt, dT_dt]
