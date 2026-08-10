import numpy as np

def rhs(t, y, params):
    # Constants and input parameters
    F = params['F']  # volumetric flow rate (m^3/s)
    V = params['V']  # constant liquid volume (m^3)
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']
    CAin = params['CAin']
    CBin = params['CBin']
    CCin = params['CCin']
    CDin = params['CDin']
    CEin = params['CEin']

    # Inflow concentrations
    Ca_in = F * (CAin - y[0])  # species A
    Cb_in = F * (CBin - y[1])  # species B
    Cc_in = F * (CCin - y[2])  # species C
    Cd_in = F * (CDin - y[3])  # species D
    Ce_in = F * (CEin - y[4])  # species E

    # Species mole balances
    dC_A_dt = Ca_in - k2 * y[0] + k1 * y[1]**2 / V * y[4]
    dC_B_dt = Cb_in - k3 * y[1] + k4 * y[1] / V * y[3] - 2 * k1 * y[1]**2 / V * y[4]
    dC_C_dt = Cc_in + k3 * y[1] - k1 * y[1]**2 / V * y[4] + k2 * y[0] / V * y[4]
    dC_D_dt = Cd_in + k4 * y[1] / V * y[3] - k3 * y[1] / V * y[4]
    dC_E_dt = Ce_in + 2 * k1 * y[1]**2 / V * y[4] - k2 * y[0] / V * y[4] + k2 * y[0] / V * y[3]

    # Return the derivative vector
    return np.array([dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt])