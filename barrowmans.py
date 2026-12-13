import math

def finset_CNalpha(ddef, d, s, a, b, m, n):
    """Normal Force Coefficient for fin sets of 3-4 fins
    :param ddef: diameter of the rocket
    :type ddef: float
    :param d: diameter of the rocket @ Fin interface
    :type d: float
    :param s: span of the fin (semispan of rocket)
    :type s: float
    :param a: root chord of the fin
    :type a: float
    :param b: tip chord of the fin
    :type b: float
    :param m: sweep length of the fin
    :type m: float
    :param n: number of fins
    :type n: int
    """
    r = d/2
    K_fb = 1 + r/(s + r)
    l = math.sqrt(s**2 + (m + (b-a)/2)**2)
    C_Nalpha = K_fb * (4 * n * (s/ddef)**2) / (1 + math.sqrt(1 + (2 * l / (a+b))**2))
    return C_Nalpha

def finset_cp(m, a, b, xf):
    """Center of Pressure for a fin
    :param m: sweep length of the fin
    :type m: float
    :param a: root chord of the fin
    :type a: float
    :param b: tip chord of the fin
    :type b: float
    :param xf: location of the fin
    :type xf: float
    """
    cp = xf + (m * (a + 2*b) / (3 * (a+b))) + (1/6) * (a + b - (a*b)/(a+b))
    return cp