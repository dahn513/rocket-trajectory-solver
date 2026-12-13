import math
import numpy as np
import rocketdynamics as rd
import solvers

def linInterp(x0, x1, y0, y1, y_target):
    return x0 + (y_target - y0) * (x1 - x0) / (y1 - y0)

def Simulation(vehicle, rail_cant, rail_length, dt = 0.01, t_max = 600.0):
    theta0 = math.radians(rail_cant)
    state = np.array([0.0, 0.0, 0.0, 0.0, theta0, 0.0, vehicle.m0])
    t = 0.0
    phase = "rail"
    open_chutes = []
    closed_chutes = list(vehicle.parachutes)
    burnout = False
    T_log = [t]
    states_log = [state]
    events = []

    while t <= t_max:
        f = lambda time, s: rd.rocket_ode(time, s, vehicle, phase, open_chutes)
        new = solvers.rk4_step(f, t, state, dt)

        if phase != "rail" and new[1] <= 0 and new[3] < 0:
            t_land = linInterp(t, t + dt, state[1], new[1], 0)
            T_log.append(t + dt);
            states_log.append(new)
            events.append(("LANDING", t_land))
            break

        for chute in list(closed_chutes):
            if chute.trigger == "apogee" or (chute.trigger == "altitude" and phase == "descent"):
                event_param_old = chute.event_parameter_check(t, state[1], state[3])
                event_param_new = chute.event_parameter_check(t + dt, new[1], new[3])
                if event_param_old > 0 and event_param_new <= 0:
                    t_deploy = linInterp(t, t+dt, event_param_old, event_param_new, 0)
                    closed_chutes.remove(chute)
                    open_chutes.append(chute)
                    phase = "descent"
                    new[5] = 0.0
                    events.append((f"{chute.name} OPEN",t_deploy))
        state = new
        t += dt
        T_log.append(t)
        states_log.append(state)

        if phase == "rail" and math.sqrt(state[0]**2 + state[1]**2) >= rail_length:
            phase = "flight"
            events.append("LEFT RAIL")

        if t >= vehicle.motor.burn_t and not burnout:
            burnout = True
            events.append("BURNOUT")

    return np.array(T_log), np.array(states_log), events





