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
    # - Single perfectly mixed CSTR, constant volume V (F_in = F_out = F).
    # - Constant liquid density rho and heat capacity Cp (no dependence on
    #   composition or temperature); feed and reactor contents share rho, Cp.
    # - Irreversible first-order reaction A -> B, rate r = k(T) * CA
    #   (mol / (m^3 s)), consuming A and producing B at the same molar rate.
    # - Arrhenius rate constant k(T) = k0 * exp(-Ea / (R * T)), T in Kelvin.
    # - dHr is the reaction enthalpy per mole of A reacted (negative for
    #   exothermic reactions); heat release rate = -dHr * r * V.
    # - Jacket heat removal follows Q = UA * (T - Tc) (positive when reactor
    #   is hotter than coolant), with UA constant.
    # - No heat of mixing, no volume change on reaction, no phase change.
    # - Perfect mixing: outlet concentrations/temperature equal in-tank values.

    k = k0 * math.exp(-Ea / (R * T))
    r = k * CA  # mol/(m^3 s)

    dCA_dt = (F / V) * (CAin - CA) - r
    dCB_dt = (F / V) * (CBin - CB) + r
    dT_dt = (F / V) * (Tin - T) + (-dHr) * r / (rho * Cp) - UA * (T - Tc) / (rho * Cp * V)

    return [dCA_dt, dCB_dt, dT_dt]
