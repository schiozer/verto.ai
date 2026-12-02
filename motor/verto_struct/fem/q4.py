"""Funções de forma bilineares Q4, Jacobiano e mapeamento inverso."""
from __future__ import annotations

import numpy as np

XI = np.array([-1.0, 1.0, 1.0, -1.0])
ETA = np.array([-1.0, -1.0, 1.0, 1.0])
G2 = 1.0 / np.sqrt(3.0)
GAUSS2 = [(-G2, -G2), (G2, -G2), (G2, G2), (-G2, G2)]   # pesos 1


def shape(xi: float, eta: float):
    N = 0.25 * (1 + XI * xi) * (1 + ETA * eta)
    dN = 0.25 * np.vstack([XI * (1 + ETA * eta), ETA * (1 + XI * xi)])   # d/dξ, d/dη
    return N, dN


def jacobian(xy: np.ndarray, xi: float, eta: float):
    """Retorna N, dN/dx (2x4), J (2x2: [[x_ξ, y_ξ],[x_η, y_η]]), detJ."""
    N, dN = shape(xi, eta)
    J = dN @ xy
    det = J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]
    if det <= 0:
        raise ValueError("Jacobiano não positivo: elemento distorcido ou numeração horária.")
    dNxy = np.linalg.solve(J, dN)
    return N, dNxy, J, det


def inverse_map(xy: np.ndarray, x: float, y: float, tol: float = 1e-12):
    """(ξ, η) do ponto (x, y) no elemento, por Newton. Retorna None se fora (com folga)."""
    xi = eta = 0.0
    for _ in range(30):
        N, dN = shape(xi, eta)
        r = N @ xy - (x, y)
        J = dN @ xy
        d = np.linalg.solve(J.T, r)
        xi -= d[0]
        eta -= d[1]
        if abs(d).max() < tol:
            break
    if abs(xi) <= 1 + 1e-9 and abs(eta) <= 1 + 1e-9:
        return xi, eta
    return None
