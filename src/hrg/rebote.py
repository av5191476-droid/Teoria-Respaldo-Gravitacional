"""Dinámica de la restauración (sección 5)."""
from math import expm1, log, pi, exp

import numpy as np

from .constantes import ANIO, T_P, masa_planck

COEF_PAGE = (1 - 2**-1.5) * 5120 * pi


def factor_escala(tau, rho_c: float = 1.0):
    """Rebote de polvo, ec. (5.2), con G = 1."""
    return (1 + 6 * pi * rho_c * np.asarray(tau, dtype=float) ** 2) ** (1 / 3)


def tiempo_page(masas_solares: float) -> float:
    """Tiempo de Page en años, ec. (5.3)."""
    return COEF_PAGE * masa_planck(masas_solares) ** 3 * T_P / ANIO


def tiempo_rebote(masas_solares: float, p: float = 2.0, chi: float = 1.0) -> float:
    """tau_b = chi (M/m_P)^p t_P, en años."""
    if chi <= 0:
        raise ValueError("chi debe ser positivo")
    return chi * masa_planck(masas_solares) ** p * T_P / ANIO


def probabilidad_restauracion(masas_solares: float, p: float = 2.0, chi: float = 1.0) -> float:
    """Probabilidad de rebote antes del tiempo de Page, ec. (5.4)."""
    if chi <= 0:
        raise ValueError("chi debe ser positivo")
    ln_x = log(COEF_PAGE / chi) + (3 - p) * log(masa_planck(masas_solares))
    return 1.0 if ln_x > 4 else -expm1(-exp(ln_x))
