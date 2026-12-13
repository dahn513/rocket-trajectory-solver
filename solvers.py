import numpy as np

def rk4(f, x0, x_max, y0, dx):
    """Runga-Kutta 4th Order Solver
    :param f: function to solve
    :type f: callable
    :param x0: initial value of x
    :type x0: float
    :param x_max: maximum value of x
    :type x_max: float
    :param y0: initial state vector
    :type y0: list
    :param dx: step size
    :type dx: float
    :return: tuple of time array and state array
    """
    y = np.asarray(y0)
    N = round((x_max - x0) / dx)
    t = x0 + np.arange(N + 1) * dx
    Y = np.zeros((N + 1, len(y0)))
    Y[0] = y
    for i in range(N):
        k1 =  np.ravel(f(t[i], y[0], y[1], y[2]))
        yt = y + dx/2 * k1
        k2 = np.ravel(f(t[i] + dx/2, yt[0], yt[1], yt[2]))
        yt = y + dx/2 * k2
        k3 = np.ravel(f(t[i] + dx/2, yt[0], yt[1], yt[2]))
        yt = y + dx * k3
        k4 = np.ravel(f(t[i] + dx, yt[0], yt[1], yt[2]))
        y += dx/6 * (k1 + 2*k2 + 2*k3 + k4)
        Y[i + 1] = y
    return t, Y