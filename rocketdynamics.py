import math
import numpy as np
import atmosphere as atm

def rocket_ode(t, state, vehicle, phase, open_chutes=()):
    x, y, xdot, ydot, theta, omega, m = state

    v_mag = np.sqrt(xdot**2 + ydot**2)
    rho = atm.atmDensity(y)
    c = math.sqrt(1.4 * 287.05 * atm.atmTemp(y))
    q = rho * v_mag**2 / 2
    mach = v_mag/c
    gamma = math.atan2(ydot, xdot)
    alpha = theta - gamma

    T = vehicle.thrust(t)
    D = q * vehicle.dragxarea(mach, t, open_chutes)

    Fx = T * math.cos(theta)
    Fy = T * math.sin(theta) - m * 9.81

    if v_mag > 1e-6:
        Fx -= D * math.cos(gamma)
        Fy -= D * math.sin(gamma)

    if phase == "flight":
        N = vehicle.F_norm(q, alpha)
        Fx += N * -math.sin(theta)
        Fy += N * math.cos(theta)
        M = vehicle.pitch_moment(q, alpha, omega, v_mag, m)
        dtheta = omega
        domega = M / vehicle.inertia(m)

    elif phase == "rail":
        F_axial = Fx * math.cos(theta) + Fy * math.sin(theta)
        F_axial = max(F_axial, 0.0) # Added because Rocket moves down (through the ground) when the simulation starts and thrust is 0
        Fx = F_axial * math.cos(theta)
        Fy = F_axial * math.sin(theta)
        domega = 0.0
        dtheta = 0.0

    elif phase == "descent":
        dtheta = 0.0
        domega = 0.0

    return np.array([xdot, ydot, Fx / m, Fy / m, dtheta, domega, -vehicle.mdot(t)])