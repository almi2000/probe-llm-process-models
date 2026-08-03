def rhs(t, y, params):
    # State vector: y = [C_A, C_B, T]
    C_A, C_B, T = y
    # Extract parameters
    F = params['F']  # m^3/s
    V = params['V']  # m^3
    k0 = params['k0']  # s^-1
    Ea = params['Ea']  # J/mol
    R = params['R']  # J/(mol·K)
    dHr = params['dHr']  # J/mol (negative for exothermic)
    rho = params['rho']  # kg/m^3
    Cp = params['Cp']  # J/(kg·K)
    UA = params['UA']  # W/(K·m^2) - note: unit consistency assumed
    Tin = params['Tin']  # K
    Tc = params['Tc']  # K
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    # Reaction rate constant (Arrhenius)
    k = k0 * np.exp(-Ea / (R * T))

    # Material balance for A: d(C_A)/dt = (F/V)*(CAin - C_A) - k*C_A
    dC_A_dt = (F/V) * (CAin - C_A) - k * C_A

    # Material balance for B: d(C_B)/dt = (F/V)*(CBin - C_B) + k*C_A
    dC_B_dt = (F/V) * (CBin - C_B) + k * C_A

    # Energy balance: dT/dt = (F*ρ*Cp*(Tin - T) + UA*(Tc - T)) / (ρ*Cp*V)
    # Note: UA is assumed to be in W/(K·m^2) but since we have V in m^3, we need to ensure units match.
    # However, for a jacketed CSTR, the heat transfer area is not provided, so we assume UA is already scaled for the reactor volume (i.e., UA is in W/K, or we assume a unit area for simplicity).
    # But since the problem states "overall coefficient UA", we assume it's in W/(K·m^2) and that the reactor has a heat transfer area A such that UA*A is the total heat transfer rate.
    # However, since the problem doesn't specify A, we assume UA is given as total heat transfer coefficient (W/K) for the reactor.
    # Let's assume UA is in W/K (i.e., already scaled for the reactor).
    # If UA were in W/(K·m^2), we would need A, but since it's not provided, we proceed with UA as total heat transfer coefficient.
    # For consistency, we'll assume UA is total heat transfer coefficient (W/K) as implied by standard CSTR models.
    dT_dt = (F * rho * Cp * (Tin - T) + UA * (Tc - T)) / (rho * Cp * V)

    return [dC_A_dt, dC_B_dt, dT_dt]