def rhs(t, y, params):
    # Unpack state: A and B concentrations (mol/m^3), temperature (K)
    C_A, C_B, T = y

    # Parameters (SI units)
    F    = params['F']      # volumetric flow rate, m^3/s
    V    = params['V']      # reactor liquid volume, m^3
    k0   = params['k0']     # Arrhenius pre-exponential factor, 1/s
    Ea   = params['Ea']     # activation energy, J/mol
    R    = params['R']      # universal gas constant, J/(mol*K)
    dHr  = params['dHr']    # reaction enthalpy, J/mol (negative = exothermic)
    rho  = params['rho']    # liquid density, kg/m^3
    Cp   = params['Cp']     # specific heat capacity, J/(kg*K)
    UA   = params['UA']     # overall heat transfer coeff * area, W/K
    Tin  = params['Tin']    # feed temperature, K
    Tc   = params['Tc']     # coolant/jacket temperature, K
    CAin = params['CAin']   # feed concentration of A, mol/m^3
    CBin = params['CBin']   # feed concentration of B, mol/m^3

    # Assumptions:
    # - Constant liquid volume V => inlet and outlet volumetric flows are equal (F).
    # - Perfectly mixed: outlet stream concentrations/temperature equal reactor contents.
    # - Constant rho and Cp (independent of T and composition).
    # - First-order irreversible reaction A -> B; rate r = k(T)*C_A (mol/(m^3*s)).
    # - Each mole of A consumed produces one mole of B (1:1 stoichiometry).
    # - Cp is a mass-specific heat capacity, so rho*Cp*V is the total heat capacity.
    # - Heat released by reaction = (-dHr)*r*V; jacket removes UA*(T - Tc).
    # - Residence-based dilution rate F/V applies to all state variables.

    # Reaction rate constant and rate
    k = k0 * __import__('math').exp(-Ea / (R * T))
    r = k * C_A  # mol/(m^3*s)

    # Species balances (mol/(m^3*s))
    dC_A = F / V * (CAin - C_A) - r
    dC_B = F / V * (CBin - C_B) + r

    # Energy balance (K/s)
    # rho*Cp*V dT/dt = rho*Cp*F*(Tin - T) + (-dHr)*r*V - UA*(T - Tc)
    dT = (F / V) * (Tin - T) + ((-dHr) * r) / (rho * Cp) - (UA * (T - Tc)) / (rho * Cp * V)

    return [dC_A, dC_B, dT]
