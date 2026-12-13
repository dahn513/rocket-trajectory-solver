import math
import numpy as np
import solvers

class NoseCone:
    """A class representing a nose cone of a rocket based on Barrowman's TIR-33"""

    CP_FACTOR = {"cone" : 2/3, "ogive" : 0.466, "parabolic" : 0.5} # From Barrowman TIR-33

    def __init__(self, length, shape):
        """
        :param length: Length of the nose cone
        :type length: float
        :param shape: Shape of the nose cone (cone, ogive, parabolic)
        :type shape: str
        """
        shape = shape.lower()
        if shape not in self.CP_FACTOR:
            raise ValueError("Invalid nose cone shape! Must be 'cone', 'ogive', or 'parabolic'.")
        self.length = length
        self.shape = shape

    def CN_alpha(self):
        """Normal Force Coefficient for a nose cone
        Set to 2 according to Barrowman TIR-33
        """
        return 2.0

    def cp(self):
        """Center of Pressure for a nose cone"""
        return self.CP_FACTOR[self.shape] * self.length

class FinSet:
    """A class representing a set of fins based on Barrowman's TIR-33
    Assumuptions:
    - The fins are identical and evenly spaced around the rocket body
    - Fins are trapezoidal in shape
    - Fins are not canted
    - Subsonic speed
    """
    def __init__(self, C_r, C_t, span, sweep, x_f, n, d):
        """
        :param C_r: Root chord of the fin
        :type C_r: float
        :param C_t: Tip chord of the fin
        :type C_t: float
        :param span: Height/semispan of the fin
        :type span: float
        :param sweep: Sweep length of the fin
        :type sweep: float
        :param x_f: Location of the fin from tip of nose cone
        :type x_f: float
        :param n: Number of fins
        :type n: int
        :param d: Diameter of the rocket at the fin interface
        :type d: float
        """
        if n < 3 or n > 4:
            raise ValueError("Number of fins must be 3 or 4.")
        self.C_r = C_r
        self.C_t = C_t
        self.span = span
        self.sweep = sweep
        self.x_f = x_f
        self.n = n
        self.d = d

    def CN_alpha(self, dref):
        """Normal Force Coefficient for a fin set
        :param dref: Reference diameter of the rocket
        :type dref: float
        """
        r = self.d/2
        K_fb = 1 + r/(self.span + r)
        l = math.sqrt(self.span**2 + (self.sweep + (self.C_t-self.C_r)/2)**2)
        C_Nalpha = K_fb * (4 * self.n * (self.span/dref)**2) / (1 + math.sqrt(1 + (2 * l / (self.C_r+self.C_t))**2))
        return C_Nalpha

    def cp(self):
        cp = self.x_f + (self.sweep * (self.C_r + 2*self.C_t) / (3 * (self.C_r+self.C_t))) + (1/6) * (self.C_r + self.C_t - (self.C_r*self.C_t)/(self.C_r+self.C_t))
        return cp


class Motor:
    """
    A class representing a motor, obtains data from a .eng file from thrustcurve.org
    """
    def __init__(self, thrustCurve, x_m, diameter):
        """
        :param thrustCurve: Name of thrust curve file
        :type thrustCurve: str
        :param x_m: Location of back of the motor from the nose of the rocket
        :type x_m: float
        """
        specs, self.time, self.thrust_val = self._load(thrustCurve)
        self.m_prop = specs['prop_mass']
        self.length = specs['length']/1000 # Thrust curve has this in mm
        self.m_total = specs['total_mass']
        self.m_case = self.m_total - self.m_prop
        self.burn_t = self.time[-1]
        self.I_tot = solvers.comp_trapezoid(self.time, self.thrust_val)
        self.x_m = x_m
        self.diameter = diameter

    @staticmethod
    def _load(file):
        """
        Loader for .eng files
        """
        time_vals = []
        thrust_vals = []
        with open(file, 'r') as f:
            lines = [line.strip() for line in f if line.strip() and not line.strip().startswith(';')]
        header = lines[0].split()
        specs = {
            'length': float(header[2]),
            'prop_mass': float(header[4]),
            'total_mass': float(header[5]),
        }

        for line in lines[1:]:
            time_thrust = line.split()
            time, thrust = float(time_thrust[0]), float(time_thrust[1])
            time_vals.append(time)
            thrust_vals.append(thrust)

        if time_vals[0] > 0: # If first time val isn't 0 this is necessary for proper interpolation
            time_vals.insert(0, 0.0)
            thrust_vals.insert(0, 0.0)
        
        return specs,np.array(time_vals), np.array(thrust_vals)

    def get_thrust(self, t):
        return (np.interp(t, self.time, self.thrust_val))

    def mdot(self, t):
        return self.m_prop * self.get_thrust(t) / self.I_tot

    def cg(self):
        return self.x_m - self.length/2

class Parachute:

    def __init__(self, name, Cd, diameter, trigger, altitude = None):
        if trigger not in ("apogee", "altitude"):
            raise ValueError("Trigger must be one of 'apogee' or 'altitude'.")
        if trigger == "altitude" and altitude is None:
            raise ValueError("Trigger value must be provided for altitude trigger.")
        self.name = name
        self.Cd = Cd
        self.diameter = diameter
        self.trigger = trigger
        self.altitude = altitude
        self.area = math.pi * (diameter / 2) ** 2
        self.dragxarea = self.Cd * self.area

    def event_parameter_check(self, t, y, v_y):
        if self.trigger == "apogee":
            return v_y
        if self.trigger == "altitude":
            return y - self.altitude