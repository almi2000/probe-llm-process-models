def rhs(t, y, params):
    # Unpack state: A and B concentrations (mol/m^3), temperature (K)
    C_A, C_B, T = y

    # Unpack parameters (all SI units)
    F    = params['F']      # volumetric flow rate, m^3/s (assumed inlet = outlet, constant V)
    V    = params['V']      # liquid volume, m^3
    k0   = params['k0']     # pre-exponential factor, 1/s
    Ea   = params['Ea']     # activation energy, J/mol
    R    = params['R']      # gas constant, J/(mol*K)
    dHr  = params['dHr']    # reaction enthalpy, J/mol (negative for exothermic)
    rho  = params['rho']    # density, kg/m^3
    Cp   = params['Cp']     # specific heat capacity, J/(kg*K)
    UA   = params['UA']     # overall heat transfer coeff * area, W/K
    Tin  = params['Tin']    # feed temperature, K
    Tc   = params['Tc']     # coolant temperature, K
    CAin = params['CAin']   # feed concentration of A, mol/m^3
    CBin = params['CBin']   # feed concentration of B, mol/m^3

    # Assumptions:
    #  - Perfectly mixed CSTR; outlet stream has reactor conditions (C_A, C_B, T).
    #  - Constant liquid volume V (inlet volumetric flow = outlet, i.e. F constant),
    #    constant density rho and heat capacity Cp.
    #  - Irreversible first-order reaction A -> B: rate r = k(T)*C_A (mol/(m^3*s)),
    #    consuming A and producing B stoichiometrically 1:1.
    #  - Heat generation = -dHr * r * V (positive when dHr<0, exothermic).
    #  - Jacket cooling term Q = UA*(Tc - T); mixing enthalpy uses rho*Cp per volume.
    #  - No volume change on reaction, negligible input/output work besides flow enthalpy.

    # Arrhenius rate constant and reaction rate
    k = k0 * exp_safe(Ea, R, T, k0)
    r = k * C_A  # mol/(m^3*s)

    # Species balances (mol/(m^3*s))
    dC_A = F / V * (CAin - C_A) - r
    dC_B = F / V * (CBin - C_B) + r

    # Energy balance (K/s)
    dT = (F / V * (Tin - T)
          + (-dHr) * r / (rho * Cp)
          + UA * (Tc - T) / (rho * Cp * V))

    return [dC_A, dC_B, dT]


def exp_safe(Ea, R, T, k0):
    # Helper for the Arrhenius exponential; kept explicit for clarity.
    import math
    return math.exp(-Ea / (R * T))
