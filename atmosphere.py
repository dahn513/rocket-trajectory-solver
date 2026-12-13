import numpy as np

def atmTemp(alt):
    """
    Standard Atmospheric Model for Temperature in Kelvin
    :param alt: Altitude in meters
    :type alt: float
    """
    if alt < 11000:
        return (288.19 - 0.00649 * alt)
    elif alt < 25000:
        return (216.69)
    else:
        return (141.94 + 0.0299 * alt)

def atmPressure(alt):
    if alt < 11000:
        return (101.29 * (atmTemp(alt) / 288.08)**5.256)
    elif alt < 25000:
        return (22.65 * np.exp(1.73 - 0.000157*alt))
    else:
        return (2.488 * (atmTemp(alt)/216.6)**-11.388)

def atmDensity(alt):
    return (atmPressure(alt) / (0.2869 * atmTemp(alt)))