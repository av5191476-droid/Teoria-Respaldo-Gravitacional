"""Teoría de la información del respaldo (sección 4). Entropías en nats."""
from dataclasses import dataclass
from math import log, pi

import numpy as np

from .constantes import entropia_bh, masa_planck


def entropia(rho: np.ndarray) -> float:
    """Entropía de von Neumann."""
    p = np.linalg.eigvalsh(rho)
    p = p[p > 1e-14]
    return float(-np.sum(p * np.log(p)))


def isometria_aleatoria(d_ent: int, d_sal: int, rng: np.random.Generator) -> np.ndarray:
    """Isometría de Haar de dimensión d_sal x d_ent."""
    if d_sal < d_ent:
        raise ValueError("una isometría exige d_sal >= d_ent")
    z = rng.normal(size=(d_sal, d_ent)) + 1j * rng.normal(size=(d_sal, d_ent))
    q, t = np.linalg.qr(z)
    return q * (np.diag(t) / np.abs(np.diag(t)))


@dataclass(frozen=True)
class Reparto:
    phi_padre: float
    phi_hijo: float


def simular_reparto(d_mensaje: int, d_padre: int, d_hijo: int, semilla: int = 0) -> Reparto:
    """Reparte al azar un mensaje entre padre e hijo y mide phi, ec. (4.1).

    El mensaje está entrelazado al máximo con una referencia Q. La
    Proposición 4.1 predice phi_padre + phi_hijo = 1.
    """
    if min(d_mensaje, d_padre, d_hijo) < 1 or d_mensaje < 2:
        raise ValueError("dimensiones no válidas")
    V = isometria_aleatoria(d_mensaje, d_padre * d_hijo, np.random.default_rng(semilla))
    psi = (V.T / np.sqrt(d_mensaje)).reshape(d_mensaje, d_padre, d_hijo)
    S_Q = log(d_mensaje)

    def phi(estado):  # ejes (Q, X, resto)
        q, x, _ = estado.shape
        qx = estado.reshape(q * x, -1)
        s_qx = entropia(qx @ qx.conj().T)
        xx = np.einsum("axb,ayb->xy", estado, estado.conj())
        return (S_Q + entropia(xx) - s_qx) / (2 * S_Q)

    return Reparto(phi(psi), phi(psi.transpose(0, 2, 1)))


def cota_cuello(r_menos: float, r_mas: float) -> float:
    """Fracción máxima restaurada, ec. (4.3). Supone holografía en r-."""
    if not 0 < r_menos <= r_mas:
        raise ValueError("se requiere 0 < r- <= r+")
    return (r_menos / r_mas) ** 2


@dataclass(frozen=True)
class FichaCuello:
    entropia_total: float
    phi_nucleo_planck: float
    phi_densidad_planck: float
    entropia_semilla: float
    bits_semilla: float


def ficha_cuello(masas_solares: float) -> FichaCuello:
    """Fila de la Tabla 1 para un agujero negro sin rotación."""
    m = masa_planck(masas_solares)
    r_mas, r_dens = 2 * m, m ** (1 / 3)  # en longitudes de Planck
    s = pi * r_dens**2
    return FichaCuello(entropia_bh(masas_solares), cota_cuello(1, r_mas), cota_cuello(r_dens, r_mas), s, s / log(2))


def perdida_tolerable(n: int, k: int) -> int:
    """Nodos que puede perder un código [[n,k,d]] según Singleton, ec. (4.7)."""
    if not 0 < k <= n:
        raise ValueError("se requiere 0 < k <= n")
    return (n - k) // 2
