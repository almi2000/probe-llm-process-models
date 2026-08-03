def rhs(t, y, params):
    # State vector: y = [C_A, C_B, T]
    C_A, C_B, T = y
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k0 = params['k0']  # pre-exponential factor (s^-1)
    Ea = params['Ea']  # activation energy (J/mol)
    R = params['R']  # gas constant (J/mol·K)
    dHr = params['dHr']  # reaction enthalpy (J/mol, negative for exothermic)
    rho = params['rho']  # liquid density (kg/m^3)
    Cp = params['Cp']  # heat capacity (J/kg·K)
    UA = params['UA']  # overall heat transfer coefficient (W/K)
    Tin = params['Tin']  # inlet temperature (K)
    Tc = params['Tc']  # coolant temperature (K)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)

    # Reaction rate (first-order, irreversible A -> B)
    k = k0 * np.exp(-Ea / (R * T))  # Arrhenius rate constant (s^-1)
    r_A = k * C_A  # rate of reaction (mol/m^3·s)

    # Material balances:
    # dC_A/dt = (F/V)(CAin - C_A) - r_A
    # dC_B/dt = (F/V)(CBin - C_B) + r_A
    dC_A_dt = (F/V) * (CAin - C_A) - r_A
    dC_B_dt = (F/V) * (CBin - C_B) + r_A

    # Energy balance (assuming constant density and Cp):
    # dT/dt = (1/(rho*Cp*V)) * [F*(Cp*(Tin - T)) + UA*(Tc - T) + dHr*r_A]
    # Note: dHr is negative for exothermic, so the reaction term is -dHr*r_A for energy release
    # But since dHr is negative, -dHr*r_A becomes positive, which is correct.
    dT_dt = (1/(rho*Cp*V)) * (F * Cp * (Tin - T) + UA * (Tc - T) + dHr * r_A)

    return [dC_A_dt, dC_B_dt, dT_dt]