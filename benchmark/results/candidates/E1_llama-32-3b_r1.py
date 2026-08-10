import numpy as np

def rhs(t, y, params):
    # Inflow rates (mol/s)
    F_A = params['F'] * params['CAin']
    F_B = params['F'] * params['CBin']
    F_C = params['F'] * params['CCin']
    F_D = params['F'] * params['CDin']
    F_E = params['F'] * params['CEin']

    # Outflow rates (mol/s)
    outflow_rates = np.zeros(5)  # All species leave with same rate
    for i in range(5):
        outflow_rates[i] = y[i] / params['V'] * params['F']

    # Net generation rates (mol/s)
    k1 = params['k1']
    k2 = params['k2']
    k3 = params['k3']
    k4 = params['k4']

    dC_A_dt = -k2 * y[0] + F_E - outflow_rates[0]
    dC_B_dt = -k1 * y[2]**2 - k3 * y[2] + k4 * y[1] - F_B + outflow_rates[1]
    dC_C_dt = 2 * k1 * y[2]**2 - k3 * y[2] + F_C - outflow_rates[2]
    dC_D_dt = k3 * y[2] - k4 * y[1] + F_D - outflow_rates[3]
    dC_E_dt = 2 * k1 * y[2]**2 + 2 * k2 * y[0] + k3 * y[2] - k4 * y[1] + F_E - outflow_rates[4]

    return np.array([dC_A_dt, dC_B_dt, dC_C_dt, dC_D_dt, dC_E_dt])