"""Espectro linealizado de la acción de seis derivadas (sección 2.4)."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Acoplamientos:
    """Coeficientes de la acción (2.1)."""

    alpha: float
    beta: float
    eta: float = 0.0
    gamma: float = 1.0

    def __post_init__(self):
        if self.gamma <= 0:
            raise ValueError("gamma debe ser positivo")

    @property
    def q2(self) -> float:
        """P2 = gamma (1 + q2 k^4), espín 2."""
        return (self.beta + 4 * self.eta) / self.gamma

    @property
    def q0(self) -> float:
        """P0 = gamma (1 + q0 k^4), espín 0."""
        return -2 * (3 * self.alpha + self.beta + self.eta) / self.gamma

    @property
    def sin_taquiones(self) -> bool:
        """Condición (2.7): no hay polos en k^2 real positivo."""
        return self.q2 >= 0 and self.q0 >= 0

    def polos_taquionicos(self) -> dict[str, float]:
        """Valores K de los polos en k real, por sector."""
        return {n: (-q) ** -0.25 for n, q in (("espin2", self.q2), ("espin0", self.q0)) if q < 0}


TFG_MODERADO = Acoplamientos(5, 5, 0, 5)
TFG_DOMINANTE = Acoplamientos(50, 50, 0, 1)
HRG_EJEMPLO = Acoplamientos(-3, 1, 2, 1)


def _envolvente(q: float, r):
    """E(r) tal que 1/[k^2 (1 + q k^4)] se transforma en (1 - E)/r."""
    if q > 0:
        x = q**-0.25 * r / np.sqrt(2)
        return np.exp(-x) * np.cos(x)
    if q < 0:  # valor principal: conserva una oscilación que no decae
        x = (-q) ** -0.25 * r
        return (np.exp(-x) + np.cos(x)) / 2
    return np.zeros_like(r)


def potencial(r, ac: Acoplamientos, GM: float = 1.0):
    """Potencial de una masa puntual, ec. (2.8), para r > 0."""
    r = np.asarray(r, dtype=float)
    if np.any(r <= 0):
        raise ValueError("r debe ser positivo")
    corchete = 1 - 4 / 3 * _envolvente(ac.q2, r) + _envolvente(ac.q0, r) / 3
    return -GM / (ac.gamma * r) * corchete


def potencial_central(ac: Acoplamientos, GM: float = 1.0) -> float:
    """phi(0), ec. (2.9). Exige desigualdades estrictas en (2.7)."""
    if ac.q2 <= 0 or ac.q0 <= 0:
        raise ValueError("phi(0) solo es finito y estable con q2 > 0 y q0 > 0")
    return -GM / (ac.gamma * np.sqrt(2)) * (4 / 3 * ac.q2**-0.25 - ac.q0**-0.25 / 3)
