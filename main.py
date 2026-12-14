import math
import numpy as np
import matplotlib.pyplot as plt
import componentClasses as comp
import VehicleClass as vehicle
import simulation as sim

parameters = {
    # Mass Details
    "rocket_mass": 16.631,
    "CoM_no_motor": 1.53,
    "rocket_inertia": 11.579,
    # Propulsion
    "motor_position": 2.96,
    "motor_diameter": 0.075,
    # Structure
    "diameter": 0.157,
    "nose_length": 24/39.37,
    "fins_root_chord": 6.000/39.37,
    "fins_tip_chord": 2.000/39.37,
    "fins_height": 4.477/39.37,
    "sweep_length": 2.833/39.37,
    "fin_position": 2.96 - (6 / 39.37) - (1.25 / 39.37),  # From nosecone
    "n_fin": 4,
    "nose_shape": "ogive",
    # Parachute
    "drogue_parachute_cd": 1.55,
    "drogue_radius": 12/39.37,
    "main_parachute_cd": 2.2,
    "main_radius": 42/39.37,
    "main_deploy": 600 * 0.3048,
    # Flight
    "rail_length": 144/39.37,
    "inclination": 85,
    # Solver
    "dt": 0.01
}

def build():
    nose = comp.NoseCone(parameters["nose_length"], parameters["nose_shape"])
    fins = comp.FinSet(parameters["fins_root_chord"], parameters["fins_tip_chord"], parameters["fins_height"], parameters["sweep_length"],
                       parameters["fin_position"], parameters["n_fin"], parameters["diameter"])
    motor = comp.Motor("./data/AeroTech_L1940X.eng", parameters["motor_position"], parameters["motor_diameter"])
    chutes = [
        comp.Parachute("drogue", parameters["drogue_parachute_cd"], 2*parameters["drogue_radius"], "apogee"),
        comp.Parachute("main", parameters["main_parachute_cd"], 2*parameters["main_radius"], "altitude", parameters["main_deploy"])
    ]

    rocket = vehicle.Vehicle(parameters["diameter"], parameters["rocket_mass"], parameters["CoM_no_motor"], parameters["rocket_inertia"],
                               nose, fins, motor, "./data/OnDragCoef.csv", "./data/OffDragCoef.csv", chutes)
    return rocket

def load_openrocket(filename="./data/OpenRocketData.csv"):
    data = np.loadtxt(filename, delimiter=",", comments="#")
    t, alt, v, lateral = data[:, 0], data[:, 1], data[:, 2], data[:, 3]
    return t, alt, v, lateral

def results(t, states, events, ork=None):
    x, y, xdot, ydot, theta, omega, m = states.T
    v_mag = np.hypot(xdot, ydot)
    apo_index = np.argmax(y)

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))

    ax[0,0].plot(x, y, label="Python")
    ax[0,0].set_title('Trajectory')
    ax[0,0].set_ylabel('Altitude [m]')
    ax[0,0].set_xlabel('Downrange Distance [m]')

    ax[0,1].plot(t, y, label="Python")
    ax[0,1].set_title('Altitude')
    ax[0,1].set_ylabel('Altitude [m]')
    ax[0,1].set_xlabel('Time [s]')

    ax[1,0].plot(t, v_mag, label="Python")
    ax[1,0].set_title('Speed')
    ax[1,0].set_ylabel('Speed [m/s]')
    ax[1,0].set_xlabel('Time [s]')

    ax[1,1].plot(t, np.degrees(theta), label="Python")
    ax[1,1].set_title('Pitch Angle')
    ax[1,1].set_ylabel('Pitch Angle [deg]')
    ax[1,1].set_xlabel('Time [s]')

    print(f"Apogee: {y[apo_index]:.1f} m at t = {t[apo_index]:.2f} s")
    print(f"Max Speed: {v_mag.max():.1f} m/s")

    t_or, alt_or, v_or, lat_or = ork
    ax[0,0].plot(lat_or, alt_or, "--", label="OpenRocket")
    ax[0,1].plot(t_or, alt_or, "--", label="OpenRocket")
    ax[1,0].plot(t_or, v_or, "--", label="OpenRocket")

    apo_index_or = np.argmax(alt_or)
    print(f"OpenRocket Apogee: {alt_or[apo_index_or]:.1f} m at t = {t_or[apo_index_or]:.2f} s")
    print(f"OpenRocket Max Speed: {v_or.max():.1f} m/s")

    for a in ax.flat:
        a.legend()
        a.grid(True)

    fig.tight_layout()
    plt.show()

def export_csv(t, states, filename="flight.csv"):
    data = np.column_stack((t, states))
    header = "t [s],x [m],y [m],xdot [m/s],ydot [m/s],theta [rad],omega [rad/s],m [kg]"
    np.savetxt(filename, data, delimiter=",", header=header, comments="", fmt="%.6f")

def main():
    USLI2627 = build()
    t, states, events = sim.Simulation(USLI2627, parameters["inclination"], parameters["rail_length"], parameters["dt"])
    export_csv(t, states)
    results(t, states, events, load_openrocket())

if __name__ == "__main__":
    main()



