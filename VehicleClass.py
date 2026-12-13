import math
import numpy as np
class Vehicle:
    def __init__(self, diameter, m_dry, cg_dry, I_dry,
                 nose, fins, motor, burn_cd_curve, coast_cd_curve, parachutes = ()):
        self.m_dry = m_dry
        self.XSecArea = math.pi * diameter**2 / 4
        self.m_dry = m_dry
        self.cg_dry = cg_dry
        self.I_dry = I_dry
        self.nose = nose
        self.fins = fins
        self.motor = motor
        self.parachutes = list(parachutes)
        self.diameter = diameter

        self.m0 = m_dry + motor.m_total
        self.m_burnout = m_dry + motor.m_case

        self.CN_alpha = fins.CN_alpha(diameter) + nose.CN_alpha()
        self.cp = (fins.CN_alpha(diameter) * fins.cp() + nose.CN_alpha() * nose.cp()) / self.CN_alpha

        self.mach_burn, self.cd_burn = self._load_dragCurve(burn_cd_curve)
        self.mach_coast, self.cd_coast = self._load_dragCurve(coast_cd_curve)

    @staticmethod
    def _load_dragCurve(file):
        vals = np.loadtxt(file, delimiter=',')
        order = np.argsort(vals[:,0])
        cd, mach = vals[order, 0], vals[order, 1]
        return mach, cd

    # Mass Props -----------------------------------------------------------

    def cg(self, m):
        m_motor = m - self.m_dry
        cg_pos = (self.m_dry * self.cg_dry + m_motor * self.motor.cg())/m
        return cg_pos

    def inertia(self, m):
        m_motor = m - self.m_dry
        cg = self.cg(m)
        I_motor = m_motor * (3 * self.motor.diameter**2 + 4 * self.motor.length**2)/48
        I_tot = (self.I_dry + self.m_dry * (self.cg_dry - cg)**2) + (I_motor + m_motor * (self.motor.cg() - cg)**2)
        return I_tot

    def stability(self, m):
        return (self.cp - self.cg(m)) / self.diameter

    # Rewrap the thrust and mdot for intuitive access from vehicle

    def thrust(self,t):
        return self.motor.get_thrust(t)

    def mdot(self,t):
        return self.motor.mdot(t)

    def cd(self, mach, t):
        if t < self.motor.burn_t:
            return np.interp(mach, self.mach_burn, self.cd_burn)
        else:
            return np.interp(mach, self.mach_coast, self.cd_coast)

    def dragxarea(self, mach, t, deployed_chutes = ()):
        cdxA = 0
        if deployed_chutes:
            for i in deployed_chutes:
                cdxA += i.dragxarea
        else:
            cdxA = self.cd(mach, t) * self.XSecArea
        return cdxA

    def F_norm(self, q, alpha):
        """"
        Normal Force on the vehicle
        :param q: Dynamic pressure
        :type q: float
        :param alpha: Angle of attack
        :type alpha: float
        """
        return (q * self.XSecArea * self.CN_alpha * alpha)

    def pitch_moment(self, q, alpha, omega, v, m):
        """
        Pitch moment on the vehicle
        :param q: Dynamic pressure (Pa)
        :type q: float
        :param alpha: Angle of attack (rad)
        :type alpha: float
        :param omega: pitch rate (rad/s)
        :type omega: float
        :param v: Airspeed (m/s)
        :type v: float
        :param m: mass (kg)
        :type m: float
        """
        M_restoring = -self.F_norm(q, alpha) * (self.cp - self.cg(m))
        dx = self.fins.cp() - self.cg(m)
        M_damping = -self.fins.CN_alpha(self.diameter) * dx**2 * self.XSecArea * q * (omega / max(v, 1e-6)) 
        return (M_restoring + M_damping)