def rhs(t, y, params):
    # Unpack state: y = [C_A, C_B, T] in [mol/m^3, mol/m^3, K]
    C_A, C_B, T = y

    # Unpack parameters (all SI units)
    F   = params['F']      # volumetric flow rate [m^3/s]
    V   = params['V']      # constant liquid volume [m^3]
    k0  = params['k0']     # pre-exponential factor [1/s]
    Ea  = params['Ea']     # activation energy [J/mol]
    R   = params['R']      # gas constant [J/(mol*K)]
    dHr = params['dHr']    # reaction enthalpy [J/mol] (negative for exothermic)
    rho = params['rho']    # liquid density [kg/m^3]
    Cp  = params['Cp']     # specific heat capacity [J/(kg*K)]
    UA  = params['UA']     # overall heat transfer coeff * area [W/K]
    Tin = params['Tin']    # feed temperature [K]
    Tc  = params['Tc']     # coolant temperature [K]
    CAin = params['CAin']  # feed concentration of A [mol/m^3]
    CBin = params['CBin']  # feed concentration of B [mol/m^3]

    # Assumptions:
    #  - Constant liquid volume V (inflow = outflow = F), so no volume dynamics.
    #  - Perfectly mixed: outlet concentrations/temperature equal reactor contents.
    #  - Constant physical properties (rho, Cp) independent of T and composition.
    #  - First-order irreversible reaction A -> B, rate r = k(T)*C_A [mol/(m^3*s)].
    #  - 1 mol A consumed produces 1 mol B (stoichiometry 1:1).
    #  - Cp is a mass-specific heat capacity [J/(kg*K)]; rho*Cp*V is total heat capacity.
    #  - Heat released per mol reacted = -dHr (dHr negative for exothermic).
    #  - Jacket removes heat as UA*(T - Tc); no coolant dynamics.

    # Arrhenius rate constant [1/s] and reaction rate [mol/(m^3*s)]
    k = k0 * (2.718281828459045 ** (-Ea / (R * T)))
    r = k * C_A

    # Species balances (per unit volume), CSTR: F/V * (in - out) +/- reaction
    dCA = (F / V) * (CAin - C_A) - r
    dCB = (F / V) * (CBin - C_B) + r

    # Energy balance:
    # rho*Cp*V*dT/dt = rho*Cp*F*(Tin - T) + (-dHr)*r*V - UA*(T - Tc)
    dT = (F / V) * (Tin - T) + (-dHr) * r / (rho * Cp) - UA * (T - Tc) / (rho * Cp * V)

    return [dCA, dCB, dT]
