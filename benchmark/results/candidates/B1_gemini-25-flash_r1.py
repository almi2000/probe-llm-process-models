import numpy as np

def rhs(t, y, params):
    """
    Calculates the right-hand side of the differential equations for a CSTR.

    State vector y = [C_A, C_B, T] (mol/m^3, mol/m^3, K)
    Parameters are read from the dict `params` with keys:
    F, V, k0, Ea, R, dHr, rho, Cp, UA, Tin, Tc, CAin, CBin (SI units)
    """
    # State variables
    C_A, C_B, T = y

    # Parameters
    F = params['F']      # Volumetric flow rate (m^3/s)
    V = params['V']      # Reactor volume (m^3)
    k0 = params['k0']    # Arrhenius pre-exponential factor (1/s)
    Ea = params['Ea']    # Activation energy (J/mol)
    R = params['R']      # Ideal gas constant (J/(mol*K))
    dHr = params['dHr']  # Enthalpy of reaction (J/mol, negative for exothermic)
    rho = params['rho']  # Liquid density (kg/m^3)
    Cp = params['Cp']    # Liquid heat capacity (J/(kg*K))
    UA = params['UA']    # Overall heat transfer coefficient * Area (W/K)
    Tin = params['Tin']  # Inlet temperature (K)
    Tc = params['Tc']    # Coolant temperature (K)
    CAin = params['CAin'] # Inlet concentration of A (mol/m^3)
    CBin = params['CBin'] # Inlet concentration of B (mol/m^3)

    # --- Assumptions ---
    # 1. Perfect mixing in the CSTR.
    # 2. Constant liquid volume V.
    # 3. Constant liquid density rho and heat capacity Cp.
    # 4. Irreversible first-order reaction A -> B.
    # 5. Arrhenius temperature dependence for the rate constant.
    # 6. Exothermic reaction (dHr is negative).
    # 7. Cooling jacket with overall heat transfer coefficient UA and coolant temperature Tc.
    # 8. No volume change due to reaction.
    # 9. All parameters are constant except for the state variables.

    # Calculate the reaction rate constant k(T) using Arrhenius equation
    k_T = k0 * np.exp(-Ea / (R * T))

    # Reaction rate for species A (consumption)
    r_A = -k_T * C_A
    # Reaction rate for species B (production), based on stoichiometry A -> B
    r_B = k_T * C_A

    # Differential equations for the state variables
    # 1. Mass balance for species A: dCA/dt = (F/V)*(CAin - CA) + rA
    dCA_dt = (F / V) * (CAin - C_A) + r_A

    # 2. Mass balance for species B: dCB/dt = (F/V)*(CBin - CB) + rB
    dCB_dt = (F / V) * (CBin - C_B) + r_B

    # 3. Energy balance: dT/dt = (1/(V*rho*Cp)) * [F*rho*Cp*(Tin - T) + V*(-dHr)*(-rA) - UA*(T - Tc)]
    # Note: -dHr is positive for an exothermic reaction, making V*(-dHr)*k_T*C_A a heat generation term.
    heat_generation_reaction = V * (-dHr) * k_T * C_A
    heat_flow_in_out = F * rho * Cp * (Tin - T)
    heat_loss_to_jacket = UA * (T - Tc)

    dT_dt = (heat_flow_in_out + heat_generation_reaction - heat_loss_to_jacket) / (V * rho * Cp)

    return [dCA_dt, dCB_dt, dT_dt]