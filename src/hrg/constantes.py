"""Constantes en unidades SI y unidades de Planck."""
from math import pi, sqrt

G = 6.67430e-11
C = 2.99792458e8
HBAR = 1.054571817e-34
M_SOL = 1.98847e30
ANIO = 3.15576e7

L_P = sqrt(HBAR * G / C**3)
M_P = sqrt(HBAR * C / G)
T_P = L_P / C


def masa_planck(masas_solares: float) -> float:
    """Convierte masas solares en masas de Planck."""
    if masas_solares <= 0:
        raise ValueError("la masa debe ser positiva")
    return masas_solares * M_SOL / M_P


def entropia_bh(masas_solares: float) -> float:
    """Entropía de Bekenstein-Hawking S/k_B = 4 pi (M/m_P)^2 (sin rotación)."""
    return 4 * pi * masa_planck(masas_solares) ** 2
