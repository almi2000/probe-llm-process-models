import numpy as np

def rhs(t, y, params):
    # unpack parameters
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

    # calculate reaction rate constant
    k = k0 * np.exp(-Ea / (R * y[2]))

    # calculate mass balance for species A
    d_CA_dt = -k * y[0] + CAin / V

    # calculate mass balance for species B
    d_CB_dt =  k * y[0]

    # calculate energy balance
    d_T_dt = (1/V) * (-dHr*k*y[0]*y[0] + UA*(Tc - y[2]) / (rho*Cp)) 

    return [d_CA_dt, d_CB_dt, d_T_dt]