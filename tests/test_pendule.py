"""Tests de pendule.py : physique du double pendule et intégrateur RK4.

Les valeurs attendues sont calculées à la main à partir des paramètres
du notebook (m1 = m2 = 0.1 kg, l1 = l2 = 0.5 m, g = 9.81).
Tests rapides et déterministes, sans affichage.
"""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from pendule import (
    accel,
    coords,
    energies,
    rk4,
    systeme_analytique,
    systeme_lineaire,
    systeme_nl,
    systeme_nl_params,
    velocity_verlet,
)


# --- Équations du mouvement ---------------------------------------------------

def test_systeme_nl_equilibre_au_repos():
    derivee = systeme_nl(0, [0.0, 0.0, 0.0, 0.0])
    assert derivee == [0.0, 0.0, 0.0, 0.0]


def test_systeme_lineaire_valeurs_calculees_a_la_main():
    # y = [theta1, dtheta1, theta2, dtheta2] = [0.1, 0.5, 0.05, -0.3]
    # ddtheta1 = (-2 * 9.81 * 0.1 + 9.81 * 0.05) / 0.5 = -2.943
    # ddtheta2 = (2 * 9.81 * 0.1 - 2 * 9.81 * 0.05) / 0.5 = 1.962
    derivee = systeme_lineaire(0, [0.1, 0.5, 0.05, -0.3])
    assert derivee == pytest.approx([0.5, -2.943, -0.3, 1.962])


def test_systeme_nl_proche_du_lineaire_aux_petits_angles():
    # Aux petits angles, sin(theta) vaut presque theta : les deux modèles
    # doivent presque coïncider.
    y = [0.01, 0.0, 0.02, 0.0]
    derivee_nl = systeme_nl(0, y)
    derivee_lin = systeme_lineaire(0, y)
    assert derivee_nl == pytest.approx(derivee_lin, abs=1e-4)


def test_systeme_nl_params_egal_systeme_nl_aux_parametres_du_notebook():
    y = [0.7, 0.3, -0.4, 0.2]
    assert systeme_nl_params(0, y, 0.1, 0.1, 0.5, 0.5) == pytest.approx(systeme_nl(0, y))


def test_systeme_nl_params_change_avec_le_ratio_des_masses():
    # Quand m1 = m2, les masses se simplifient dans les équations du
    # mouvement : seules leurs proportions comptent. On fait donc varier
    # le ratio m2/m1 (0.1/0.1 contre 0.1/0.4).
    y = [0.7, 0.3, -0.4, 0.2]
    derivee_ratio_1 = systeme_nl_params(0, y, 0.1, 0.1, 0.5, 0.5)
    derivee_ratio_4 = systeme_nl_params(0, y, 0.1, 0.4, 0.5, 0.5)
    assert derivee_ratio_1 != pytest.approx(derivee_ratio_4)


def test_systeme_nl_params_inchange_si_masses_proportionnelles():
    # Doubler les deux masses à la fois ne change rien à la dynamique.
    y = [0.7, 0.3, -0.4, 0.2]
    assert systeme_nl_params(0, y, 0.1, 0.1, 0.5, 0.5) == pytest.approx(
        systeme_nl_params(0, y, 1.0, 1.0, 0.5, 0.5)
    )


def test_accel_renvoie_les_accelerations():
    y = [0.1, 0.5, 0.05, -0.3]
    assert accel(0, y, systeme_lineaire) == pytest.approx([-2.943, 1.962])


# --- Solution analytique ------------------------------------------------------

def test_systeme_analytique_retrouve_les_conditions_initiales():
    theta1, theta2 = systeme_analytique(0, 0.1, 0.05, 0.0, 0.0)
    assert theta1 == pytest.approx(0.1)
    assert theta2 == pytest.approx(0.05)


def test_systeme_analytique_egal_solve_ivp_lineaire():
    y0 = [0.1, 0.0, 0.05, 0.0]
    t = np.linspace(0, 1, 11)
    sol = solve_ivp(systeme_lineaire, (0, 1), y0, t_eval=t, rtol=1e-10, atol=1e-12)
    theta1, theta2 = systeme_analytique(t, 0.1, 0.05, 0.0, 0.0)
    assert theta1 == pytest.approx(sol.y[0], abs=1e-6)
    assert theta2 == pytest.approx(sol.y[2], abs=1e-6)


# --- Coordonnées et énergies ---------------------------------------------------

def test_coords_pendule_vers_le_bas():
    assert coords(0, 0) == pytest.approx((0.0, -0.5, 0.0, -1.0))


def test_coords_premier_pendule_horizontal():
    assert coords(np.pi / 2, 0) == pytest.approx((0.5, 0.0, 0.5, -0.5))


def test_energies_au_repos_pendule_vers_le_bas():
    # Ec = 0, Ep = -(0.2 * 9.81 * 0.5) - (0.1 * 9.81 * 0.5) = -1.4715
    Ec, Ep, Em = energies(0, 0, 0, 0)
    assert Ec == pytest.approx(0.0)
    assert Ep == pytest.approx(-1.4715)
    assert Em == pytest.approx(-1.4715)


def test_energies_cinetique_avec_vitesse():
    # dtheta1 = 1, le reste nul : Ec = 0.0125 + 0.0125 = 0.025
    Ec, Ep, Em = energies(0, 1.0, 0, 0)
    assert Ec == pytest.approx(0.025)
    assert Em == pytest.approx(Ec + Ep)


# --- Intégrateur RK4 -----------------------------------------------------------

def test_rk4_sur_equation_test():
    # dy/dt = -y, y(0) = 1 : solution exacte y(1) = e^-1
    def systeme_test(t, y):
        return [-y[0]]

    t = np.linspace(0, 1, 101)
    Y = rk4(systeme_test, t, [1.0])
    assert Y.shape == (1, 101)
    assert Y[0, 0] == pytest.approx(1.0)
    assert Y[0, -1] == pytest.approx(np.exp(-1), abs=1e-6)


def test_rk4_conserve_l_energie():
    y0 = [1.0, 0.0, 1.5, 0.0]
    t = np.linspace(0, 2, 2001)
    Y = rk4(systeme_nl, t, y0)
    _, _, Em0 = energies(y0[0], y0[1], y0[2], y0[3])
    for i in range(0, len(t), 100):
        _, _, Em = energies(Y[0, i], Y[1, i], Y[2, i], Y[3, i])
        assert abs(Em - Em0) < 1e-6


def test_rk4_egal_solve_ivp():
    y0 = [0.5, 0.0, 1.0, 0.0]
    t = np.linspace(0, 1, 1001)
    Y = rk4(systeme_nl, t, y0)
    sol = solve_ivp(systeme_nl, (0, 1), y0, t_eval=t, rtol=1e-10, atol=1e-12)
    assert Y == pytest.approx(sol.y, abs=1e-6)


def test_rk4_deterministe():
    y0 = [0.5, 0.0, 1.0, 0.0]
    t = np.linspace(0, 1, 101)
    assert np.array_equal(rk4(systeme_nl, t, y0), rk4(systeme_nl, t, y0))


# --- Velocity-Verlet -----------------------------------------------------------

def test_velocity_verlet_conserve_l_energie():
    # La dérive d'énergie de Verlet varie en dt au carré : avec 2001
    # points (dt = 1e-3) elle atteint environ 4e-3, donc on prend 10001
    # points (dt = 2e-4) pour tenir la tolérance de 1e-3.
    y0 = [1.0, 0.0, 1.5, 0.0]
    t = np.linspace(0, 2, 10001)
    Y = velocity_verlet(systeme_nl, t, y0)
    _, _, Em0 = energies(y0[0], y0[1], y0[2], y0[3])
    for i in range(0, len(t), 100):
        _, _, Em = energies(Y[0, i], Y[1, i], Y[2, i], Y[3, i])
        assert abs(Em - Em0) < 1e-3
