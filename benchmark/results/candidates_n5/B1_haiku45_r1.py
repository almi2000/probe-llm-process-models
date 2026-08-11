import numpy as np

def rhs(t, y, params):
    """
    RHS for CSTR with first-order irreversible reaction A -> B and jacket cooling.
    State vector: y = [C_A, C_B, T] (mol/m^3, mol/m^3, K)

    Assumptions:
    - Perfect mixing, constant volume and density
    - First-order irreversible reaction A -> B
    - Constant heat capacity
    - dHr is enthalpy of reaction (J/mol, negative for exothermic)
    """
    C_A, C_B, T = y

    F = params['F']
    V = params['V']
    k0 = params['k0']
    Ea = params['Ea']
    R = params['R']
    dHr = params['dHr']
    rho = params['rho']
    Cp = params['Cp']
    UA = params['UA']
    Tin = params['Tin']
    Tc = params['Tc']
    CAin = params['CAin']
    CBin = params['CBin']

    k = k0 * np.exp(-Ea / (R * T))

    dC_A_dt = (F / V) * (CAin - C_A) - k * C_A
    dC_B_dt = (F / V) * (CBin - C_B) + k * C_A
    dT_dt = (F / V) * (Tin - T) - (dHr / (rho * Cp)) * k * C_A - (UA / (rho * V * Cp)) * (T - Tc)

    return [dC_A_dt, dC_B_dt, dT_dt]
