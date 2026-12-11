"""Physique du double pendule, extraite du notebook double_pendulum.ipynb.

Les fonctions systeme_lineaire, systeme_nl, systeme_nl_params, accel,
velocity_verlet, coords et energies sont reprises telles quelles du notebook,
avec les paramètres physiques passés en arguments (valeurs par défaut :
celles du notebook). Le notebook lui-même n'est pas modifié.

Le notebook intègre avec scipy.integrate.solve_ivp (RK45 par défaut) et
Velocity-Verlet. Ce module ajoute en plus un intégrateur Runge-Kutta 4
classique (rk4), testé dans tests/test_pendule.py.
"""

import numpy as np

# Paramètres physiques du notebook (masses en kg, longueurs en m)
M1 = 0.1
M2 = 0.1
L1 = 0.5
L2 = 0.5
G = 9.81


def systeme_analytique(t, theta1_0, theta2_0, dtheta1_0, dtheta2_0,
                       m1=M1, m2=M2, l1=L1, l2=L2, g=G):
    """Solution analytique du pendule double linéarisé (petits angles)."""
    mu = m2 / m1
    omega1 = np.sqrt((g * (1 + mu) * (l1 + l2) + g * np.sqrt((1 + mu)**2 * (l1 + l2)**2 - 4 * (1 + mu) * l1 * l2)) / (2 * l1 * l2))
    omega2 = np.sqrt((g * (1 + mu) * (l1 + l2) - g * np.sqrt((1 + mu)**2 * (l1 + l2)**2 - 4 * (1 + mu) * l1 * l2)) / (2 * l1 * l2))

    A1 = (1 + mu) / mu - l1 / (mu * g) * omega1**2
    A2 = (1 + mu) / mu - l1 / (mu * g) * omega2**2

    C1 = (theta2_0 - A2 * theta1_0) / (A1 - A2)
    C2 = (A1 * theta1_0 - theta2_0) / (A1 - A2)

    phi1 = np.arcsin((dtheta2_0 - A2 * dtheta1_0) / (C1 * omega1 * (A2 - A1)))
    phi2 = np.arcsin((A1 * dtheta1_0 - dtheta2_0) / (C2 * omega2 * (A2 - A1)))

    theta1 = C1 * np.cos(omega1 * t + phi1) + C2 * np.cos(omega2 * t + phi2)
    theta2 = C1 * A1 * np.cos(omega1 * t + phi1) + C2 * A2 * np.cos(omega2 * t + phi2)

    return theta1, theta2


def systeme_lineaire(t, y, m1=M1, m2=M2, l1=L1, l2=L2, g=G):
    """Équations du mouvement linéarisées (approximation petits angles)."""
    mu = m2 / m1
    theta1, dtheta1, theta2, dtheta2 = y

    ddtheta1 = (-(1 + mu) * g * theta1 + mu * g * theta2) / l1
    ddtheta2 = ((1 + mu) * g * theta1 - (1 + mu) * g * theta2) / l2

    return [dtheta1, ddtheta1, dtheta2, ddtheta2]


def systeme_nl(t, y, m1=M1, m2=M2, l1=L1, l2=L2, g=G):
    """Équations du mouvement exactes (modèle non linéaire)."""
    theta1, dtheta1, theta2, dtheta2 = y
    delta = theta1 - theta2

    M = np.array([[(m1 + m2) * l1, m2 * l2 * np.cos(delta)],
                  [m2 * l1 * np.cos(delta), m2 * l2]])

    F = np.array([m2 * l2 * np.sin(delta) * dtheta2**2 + (m1 + m2) * g * np.sin(theta1),
                  -m2 * l1 * np.sin(delta) * dtheta1**2 + m2 * g * np.sin(theta2)])

    ddtheta1, ddtheta2 = np.linalg.solve(M, -F)
    return [dtheta1, ddtheta1, dtheta2, ddtheta2]


def systeme_nl_params(t, y, m1_p, m2_p, l1_p, l2_p, g=G):
    """Version paramétrée de systeme_nl pour faire varier les masses/longueurs."""
    return systeme_nl(t, y, m1=m1_p, m2=m2_p, l1=l1_p, l2=l2_p, g=g)


def accel(t, y, systeme):
    """Renvoie les accélérations angulaires (ddtheta1, ddtheta2) à partir d'un système d'équations du mouvement."""
    res = systeme(t, y)
    return np.array([res[1], res[3]])


def velocity_verlet(systeme, t, y0):
    """Intégration par la méthode de Velocity-Verlet."""
    N = len(t)
    dt = t[1] - t[0]

    Y = np.zeros((4, N))
    Y[:, 0] = y0
    y = np.array(y0, dtype=float)
    a = accel(t[0], y, systeme)

    for i in range(N - 1):
        theta = np.array([y[0], y[2]])
        dtheta = np.array([y[1], y[3]])

        dtheta_mid = dtheta + 0.5 * a * dt
        theta_new = theta + dtheta_mid * dt

        y_mid = np.array([theta_new[0], dtheta_mid[0], theta_new[1], dtheta_mid[1]])
        a_new = accel(t[i + 1], y_mid, systeme)

        dtheta_new = dtheta_mid + 0.5 * a_new * dt

        y = np.array([theta_new[0], dtheta_new[0], theta_new[1], dtheta_new[1]])
        a = a_new
        Y[:, i + 1] = y

    return Y


def rk4(systeme, t, y0):
    """Intégration par la méthode de Runge-Kutta 4 classique (pas fixe).

    Même signature que velocity_verlet : systeme(t, y) renvoie la dérivée,
    t est le tableau des instants, y0 l'état initial [theta1, dtheta1, theta2, dtheta2].
    Renvoie un tableau (n, N) : une ligne par variable d'état, une colonne par instant.
    """
    N = len(t)
    dt = t[1] - t[0]

    Y = np.zeros((len(y0), N))
    Y[:, 0] = y0
    y = np.array(y0, dtype=float)

    for i in range(N - 1):
        k1 = np.array(systeme(t[i], y), dtype=float)
        k2 = np.array(systeme(t[i] + dt / 2, y + dt / 2 * k1), dtype=float)
        k3 = np.array(systeme(t[i] + dt / 2, y + dt / 2 * k2), dtype=float)
        k4 = np.array(systeme(t[i] + dt, y + dt * k3), dtype=float)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        Y[:, i + 1] = y

    return Y


def coords(theta1, theta2, l1=L1, l2=L2):
    """Calcule les coordonnées cartésiennes à partir des angles."""
    x1 = l1 * np.sin(theta1)
    y1 = -l1 * np.cos(theta1)
    x2 = x1 + l2 * np.sin(theta2)
    y2 = y1 - l2 * np.cos(theta2)
    return x1, y1, x2, y2


def energies(theta1, dtheta1, theta2, dtheta2, m1=M1, m2=M2, l1=L1, l2=L2, g=G):
    """Calcule l'énergie cinétique, potentielle et mécanique totale."""
    Ec = (0.5 * m1 * l1**2 * dtheta1**2 + 0.5 * m2 * (l1**2 * dtheta1**2 + l2**2 * dtheta2**2 + 2 * l1 * l2 * dtheta1 * dtheta2 * np.cos(theta1 - theta2)))
    Ep = -(m1 + m2) * g * l1 * np.cos(theta1) - m2 * g * l2 * np.cos(theta2)
    Em = Ec + Ep
    return Ec, Ep, Em
