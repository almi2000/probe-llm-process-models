def rhs(t, y, params):
    # State vector: y = [C_A, C_B, T] in [mol/m^3, mol/m^3, K]
    from math import exp

    C_A, C_B, T = y

    # Unpack parameters (all SI units)
    F    = params['F']      # volumetric flow rate [m^3/s]
    V    = params['V']      # reactor liquid volume [m^3] (constant)
    k0   = params['k0']     # Arrhenius pre-exponential factor [1/s]
    Ea   = params['Ea']     # activation energy [J/mol]
    R    = params['R']      # universal gas constant [J/(mol*K)]
    dHr  = params['dHr']    # reaction enthalpy [J/mol] (negative for exothermic)
    rho  = params['rho']    # liquid density [kg/m^3]
    Cp   = params['Cp']     # specific heat capacity [J/(kg*K)]
    UA   = params['UA']     # overall heat-transfer coeff * area [W/K]
    Tin  = params['Tin']    # feed temperature [K]
    Tc   = params['Tc']     # coolant/jacket temperature [K]
    CAin = params['CAin']   # feed concentration of A [mol/m^3]
    CBin = params['CBin']   # feed concentration of B [mol/m^3]

    # Assumptions:
    #  - Constant liquid volume V and constant volumetric flow (inlet = outlet F),
    #    so residence time tau = V/F is constant. Density constant, no volume change.
    #  - Perfectly mixed: outlet concentrations/temperature equal reactor contents.
    #  - Irreversible first-order reaction A -> B: rate r = k(T) * C_A [mol/(m^3*s)].
    #    One mole of A consumed produces one mole of B (1:1 stoichiometry).
    #  - Arrhenius rate constant with T in Kelvin (T > 0 assumed).
    #  - Heat capacity Cp is mass-specific [J/(kg*K)]; rho*Cp gives volumetric heat capacity.
    #  - dHr is per mole of A reacted [J/mol]; heat released rate = -dHr * r * V.
    #  - Jacket removes heat Q = UA*(T - Tc); appears as -UA*(T-Tc) in energy balance.
    #  - No heat of mixing, no shaft-work, negligible kinetic/potential energy.

    # Reaction rate constant and rate
    k = k0 * exp(-Ea / (R * T))
    r = k * C_A  # [mol/(m^3*s)]

    # Species mole balances (per unit volume)
    dCA_dt = F / V * (CAin - C_A) - r
    dCB_dt = F / V * (CBin - C_B) + r

    # Energy balance:
    #   rho*Cp*V*dT/dt = rho*Cp*F*(Tin - T) + (-dHr)*r*V - UA*(T - Tc)
    dT_dt = (F / V) * (Tin - T) + (-dHr) * r / (rho * Cp) - UA * (T - Tc) / (rho * Cp * V)

    return [dCA_dt, dCB_dt, dT_dt]
