"""Modelo efectivo de Hayward (sección 3). Unidades G = c = 1.

Es un modelo ilustrativo: no se ha derivado de la acción (2.1).
"""
from math import pi, sqrt

import numpy as np


def _validar(M, ell):
    if M <= 0 or ell <= 0:
        raise ValueError("M y ell deben ser positivos")


def f(r, M: float, ell: float):
    """Función métrica (3.1)."""
    _validar(M, ell)
    r = np.asarray(r, dtype=float)
    return 1 - 2 * M * r**2 / (r**3 + 2 * M * ell**2)


def masa_critica(ell: float) -> float:
    return 3 * sqrt(3) / 4 * ell


def horizontes(M: float, ell: float) -> tuple[float, ...]:
    """Raíces positivas de r^3 - 2 M r^2 + 2 M ell^2 = 0: (), (r*,) o (r-, r+)."""
    _validar(M, ell)
    m, mc = M / ell, masa_critica(1.0)
    if abs(m / mc - 1) < 1e-12:
        return (sqrt(3) * ell,)
    if m < mc:
        return ()
    # solución trigonométrica de la cúbica con tres raíces reales
    a = 2 * m / 3
    arg = 1 - m / a**3
    ang = np.arccos(np.clip(arg, -1, 1)) / 3
    raices = [a + 2 * a * np.cos(ang - 2 * pi * k / 3) for k in range(3)]
    menor, mayor = sorted(x for x in raices if x > 0)
    for _ in range(3):  # Newton: mejora la raíz interna cuando M >> ell
        menor -= (menor**3 - 2 * m * menor**2 + 2 * m) / (3 * menor**2 - 4 * m * menor)
    return (float(menor * ell), float(mayor * ell))


def gravedad_superficial(r_h: float, ell: float) -> float:
    """kappa en un horizonte, ec. (3.2)."""
    return (r_h**2 - 3 * ell**2) / (2 * r_h**3)


def temperatura(M: float, ell: float) -> float:
    h = horizontes(M, ell)
    if not h:
        raise ValueError("sin horizonte: M es menor que la masa crítica")
    return gravedad_superficial(h[-1], ell) / (2 * pi) if len(h) == 2 else 0.0


def temperatura_maxima(ell: float) -> float:
    return 1 / (18 * pi * ell)
