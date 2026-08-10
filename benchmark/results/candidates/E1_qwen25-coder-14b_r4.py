def rhs(t, y, params):
    # Unpack parameters and state vector
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # reactor volume (m^3)
    k1 = params['k1']  # reaction rate constant for R1 (mol^2/(m^6*s))
    k2 = params['k2']  # reaction rate constant for R2 (mol/(m^3*s))
    k3 = params['k3']  # reaction rate constant for R3 (mol/(m^3*s))
    k4 = params['k4']  # reaction rate constant for R4 (mol/(m^3*s))
    
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # inlet concentration of D (mol/m^3)
    CEin = params['CEin']  # inlet concentration of E (mol/m^3)
    
    CA, CB, CC, CD, CE = y  # current concentrations (mol/m^3)
    
    # Reaction rates
    r1 = k1 * CB**2  # rate for R1: 2 B -> C + 2 E
    r2 = k2 * CA     # rate for R2: A -> E
    r3 = k3 * CB     # rate for R3: B -> C + D
    r4 = k4 * CB     # rate for R4: B -> A + D
    
    # Material balances (accumulation = inflow - outflow + net generation)
    dCA_dt = F/V * (CAin - CA) - r2 + r4  # A is consumed in R2 and produced in R4
    dCB_dt = F/V * (CBin - CB) - 2*r1 - r3 - r4  # B is consumed in R1, R3, and R4
    dCC_dt = F/V * (CCin - CC) + r1 + r3  # C is produced in R1 and R3
    dCD_dt = F/V * (CDin - CD) + r3 + r4  # D is produced in R3 and R4
    dCE_dt = F/V * (CEin - CE) + 2*r1 + r2  # E is produced in R1 and R2
    
    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]

# Assumptions:
# - The reactor is perfectly mixed and operates at constant volume.
# - The liquid density is constant, so molar flow rates equal volumetric flow rates times concentrations.
# - All reactions are irreversible with mass-action kinetics.