parameters = {
    # Mass Details
    "rocket_mass": 17.259,  # Dry mass: 19.414 kg
    # Propulsion
    "motor_struct_mass": 3.856 - 1.825,
    "burn_time": 2.2,
    "nozzle_position": 0,
    "motor_position": 2.96,
    # Aero
    "CoM_no_motor": 1.53,
    # Structure
    "radius": 0.157/2,
    "rocket_inertia": (12.2, 12.2, 0.06),
    "upper_button_position": 2.0324, # From nosecone
    "lower_button_position": 2.96 - 0.0508, # From nosecone
    "nose_length": 24/39.37,
    "fins_root_chord": 6.000/39.37,
    "fins_tip_chord": 2.000/39.37,
    "fins_height": 4.477/39.37,
    "sweep_length": 2.833/39.37,
    "fin_position": 2.96 - (6 / 39.37) - (1.25 / 39.37),  # From nosecone
    # Parachute
    "drogue_parachute_cd": 1.55,
    "lag_main": 0.242,
    "lag_drogue": 0.15,
    "sampling_rate": 20,
    "drogue_radius": 12/39.37,
    "main_parachute_cd": 2.2,
    "main_radius": 42/39.37,
    # Flight
    "rail_length": 144/39.37,
    "inclination": 85,
    "heading": 90
}