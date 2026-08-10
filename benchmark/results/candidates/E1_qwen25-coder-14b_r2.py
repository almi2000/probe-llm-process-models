def rhs(t, y, params):
    # Unpack parameters
    F = params['F']  # Volumetric flow rate (m^3/s)
    V = params['V']  # Volume of the reactor (m^3)
    k1 = params['k1']  # Rate constant for R1 (mol/(m^3*s))
    k2 = params['k2']  # Rate constant for R2 (s^-1)
    k3 = params['k3']  # Rate constant for R3 (s^-1)
    k4 = params['k4']  # Rate constant for R4 (s^-1)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    CCin = params['CCin']  # Inlet concentration of C (mol/m^3)
    CDin = params['CDin']  # Inlet concentration of D (mol/m^3)
    CEin = params['CEin']  # Inlet concentration of E (mol/m^3)

    # Unpack state variables
    CA, CB, CC, CD, CE = y

    # Rate laws
    r1 = k1 * CB**2
    r2 = k2 * CA
    r3 = k3 * CB
    r4 = k4 * CB

    # Species balances (accumulation = inflow - outflow + net generation)
    dCA_dt = F/V * (CAin - CA) - r2  # A is consumed in R2 and not produced
    dCB_dt = F/V * (CBin - CB) - 2*r1 - r3 - r4  # B is consumed in R1, R3, and R4
    dCC_dt = F/V * (CCin - CC) + r1 + r3  # C is produced in R1 and R3
    dCD_dt = F/V * (CDin - CD) + r3 + r4  # D is produced in R3 and R4
    dCE_dt = F/V * (CEin - CE) + 2*r1 + r2  # E is produced in R1 and R2

    return [dCA_dt, dCB_dt, dCC_dt, dCD_dt, dCE_dt]