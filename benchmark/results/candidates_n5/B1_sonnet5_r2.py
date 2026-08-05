def rhs(t, y, params):
    import math

    CA, CB, T = y

    F = params["F"]
    V = params["V"]
    k0 = params["k0"]
    Ea = params["Ea"]
    R = params["R"]
    dHr = params["dHr"]
    rho = params["rho"]
    Cp = params["Cp"]
    UA = params["UA"]
    Tin = params["Tin"]
    Tc = params["Tc"]
    CAin = params["CAin"]
    CBin = params["CBin"]

    # Assumptions:
    # - Constant volume V (inflow volumetric rate = outflow volumetric rate = F).
    # - Perfect mixing: outlet concentrations/temperature equal reactor internal state.
    # - Single irreversible first-order reaction A -> B, rate r = k(T)*CA (mol/(m^3 s)),
    #   consuming A and producing B at the same molar rate.
    # - Arrhenius rate constant k(T) = k0 * exp(-Ea/(R*T)), with T in Kelvin (T > 0).
    # - Constant liquid density rho and heat capacity Cp (no dependence on composition/T).
    # - Reaction enthalpy dHr is defined per mole of A reacted, negative for exothermic
    #   reaction; heat generation term is -dHr*r (positive when exothermic).
    # - Jacket/cooling heat removal modeled as UA*(T - Tc) (positive UA cools when T > Tc).
    # - No heat of mixing, no volume change on reaction, no external work term.
    # - Feed and reactor share the same constant rho, Cp (used for sensible heat balance).

    k = k0 * math.exp(-Ea / (R * T))
    r = k * CA  # reaction rate, mol/(m^3 s)

    dCA_dt = (F / V) * (CAin - CA) - r
    dCB_dt = (F / V) * (CBin - CB) + r
    dT_dt = (F / V) * (Tin - T) + (-dHr * r) / (rho * Cp) - (UA * (T - Tc)) / (rho * Cp * V)

    return [dCA_dt, dCB_dt, dT_dt]
