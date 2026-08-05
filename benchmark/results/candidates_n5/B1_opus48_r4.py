def rhs(t, y, params):
    # Unpack state: y = [C_A, C_B, T] in [mol/m^3, mol/m^3, K]
    C_A, C_B, T = y

    # Unpack parameters (all SI units)
    F   = params['F']     # volumetric feed/outlet flow rate [m^3/s]
    V   = params['V']     # constant liquid volume [m^3]
    k0  = params['k0']    # Arrhenius pre-exponential factor [1/s]
    Ea  = params['Ea']    # activation energy [J/mol]
    R   = params['R']     # universal gas constant [J/(mol*K)]
    dHr = params['dHr']   # reaction enthalpy [J/mol] (negative => exothermic)
    rho = params['rho']   # liquid density [kg/m^3]
    Cp  = params['Cp']    # specific heat capacity [J/(kg*K)]
    UA  = params['UA']    # overall heat-transfer coeff * area [W/K]
    Tin = params['Tin']   # feed temperature [K]
    Tc  = params['Tc']    # coolant (jacket) temperature [K]
    CAin = params['CAin'] # feed concentration of A [mol/m^3]
    CBin = params['CBin'] # feed concentration of B [mol/m^3]

    # Assumptions:
    # - Constant liquid volume V => inlet volumetric flow = outlet volumetric flow = F
    #   (perfectly mixed CSTR, constant density, no volume change on reaction).
    # - Reaction A -> B is irreversible, first order in A: rate r = k(T)*C_A [mol/(m^3*s)].
    #   1 mol A consumed produces 1 mol B (stoichiometry 1:1).
    # - Outlet stream is at reactor (well-mixed) conditions: C_A, C_B, T.
    # - rho, Cp, dHr constant; heat of reaction released per mole of A reacted is (-dHr).
    # - Jacket removes heat as Q = UA*(T - Tc); this leaves the reactor energy balance.
    # - Ideal (dilute) mixture: total volumetric flow unaffected by composition.

    # Arrhenius rate constant [1/s]
    k = k0 * __import__('math').exp(-Ea / (R * T))

    # Reaction rate [mol/(m^3*s)]
    r = k * C_A

    # Species mole balances (per unit volume) [mol/(m^3*s)]
    dCA_dt = F / V * (CAin - C_A) - r
    dCB_dt = F / V * (CBin - C_B) + r

    # Energy balance [K/s]
    # rho*Cp*V*dT/dt = rho*Cp*F*(Tin - T) + (-dHr)*r*V - UA*(T - Tc)
    dT_dt = (F / V) * (Tin - T) + (-dHr) * r / (rho * Cp) - UA * (T - Tc) / (rho * Cp * V)

    return [dCA_dt, dCB_dt, dT_dt]
