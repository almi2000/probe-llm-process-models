def rhs(t, y, params):
    # State vector: y = [C_A, C_B, C_C, C_D, C_E] in mol/m^3
    C_A, C_B, C_C, C_D, C_E = y
    
    # Extract parameters
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k1 = params['k1']  # rate constant for R1 (1/s)
    k2 = params['k2']  # rate constant for R2 (1/s)
    k3 = params['k3']  # rate constant for R3 (1/s)
    k4 = params['k4']  # rate constant for R4 (1/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # inlet concentration of D (mol/m^3)
    CEin = params['CEin']  # inlet concentration of E (mol/m^3)
    
    # Reaction rates (mass-action kinetics, irreversible)
    r1 = k1 * C_B**2  # R1: 2B -> C + 2E
    r2 = k2 * C_A     # R2: A -> E
    r3 = k3 * C_B     # R3: B -> C + D
    r4 = k4 * C_B     # R4: B -> A + D
    
    # Accumulation = Inflow - Outflow + Net Generation
    # For isothermal, perfectly mixed CSTR with constant volume, outflow = F * y
    # Net generation: sum of production minus consumption for each species
    
    dC_A_dt = (F/V) * (CAin - C_A) + (r4 - r2)  # R4 produces A, R2 consumes A
    dC_B_dt = (F/V) * (CBin - C_B) + (r1 - 2*r1 - r3 - r4)  # R1 consumes 2B, R3 and R4 consume 1B each
    dC_C_dt = (F/V) * (CCin - C_C) + (r1 + r3)  # R1 and R3 produce C
    dC_D_dt = (F/V) * (CDin - C_D) + (r3)  # R3 produces D
    dC_E_dt = (F/V) * (CEin - C_E) + (r1 + r2)  # R1 and R2 produce E
    
    # Simplify stoichiometric coefficients for each species
    # For B: R1 consumes 2B, R3 and R4 consume 1B each => net change: -2*r1 - r3 - r4
    # For C: R1 and R3 produce C => net change: +r1 + r3
    # For D: R3 produces D => net change: +r3
    # For E: R1 and R2 produce E => net change: +r1 + r2
    # For A: R4 produces A, R2 consumes A => net change: +r4 - r2
    
    return [dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt]