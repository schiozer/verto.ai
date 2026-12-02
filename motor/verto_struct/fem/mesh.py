"""Malhas estruturadas de quadriláteros (Q4) para placas e chapas."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Mesh2D:
    nodes: np.ndarray      # (n, 2) coordenadas x, y [m]
    elems: np.ndarray      # (ne, 4) conectividade anti-horária

    @property
    def n_nodes(self) -> int:
        return len(self.nodes)

    def where(self, fn) -> np.ndarray:
        """Índices dos nós com fn(x, y) verdadeiro. Ex.: mesh.where(lambda x, y: np.isclose(x, 0))."""
        x, y = self.nodes[:, 0], self.nodes[:, 1]
        return np.flatnonzero(fn(x, y))

    def closest(self, x: float, y: float) -> int:
        return int(np.argmin(np.hypot(self.nodes[:, 0] - x, self.nodes[:, 1] - y)))

    def element_areas(self) -> np.ndarray:
        p = self.nodes[self.elems]
        x, y = p[..., 0], p[..., 1]
        return 0.5 * np.abs((x[:, 0] - x[:, 2]) * (y[:, 1] - y[:, 3]) - (x[:, 1] - x[:, 3]) * (y[:, 0] - y[:, 2]))

    def h(self) -> float:
        """Tamanho característico de elemento (raiz da área média)."""
        return float(np.sqrt(self.element_areas().mean()))

    def check(self) -> None:
        p = self.nodes[self.elems]
        for gx, gy in ((-1, -1), (1, -1), (1, 1), (-1, 1), (0, 0)):
            dN = 0.25 * np.array([[-(1 - gy), (1 - gy), (1 + gy), -(1 + gy)],
                                  [-(1 - gx), -(1 + gx), (1 + gx), (1 - gx)]])
            J = np.einsum("ij,ejk->eik", dN, p)
            det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
            if np.any(det <= 0):
                bad = np.flatnonzero(det <= 0)[:5]
                raise ValueError(f"Elementos com Jacobiano não positivo (distorcidos/horários): {bad.tolist()}")


def quad_region(corners, nx: int, ny: int, bias_x: float = 1.0, bias_y: float = 1.0) -> Mesh2D:
    """Malha mapeada num quadrilátero (cantos anti-horários). bias > 1 adensa junto ao canto 0."""
    c = np.asarray(corners, float)
    s = np.linspace(0, 1, nx + 1) ** bias_x
    t = np.linspace(0, 1, ny + 1) ** bias_y
    S, T = np.meshgrid(s, t)
    P = ((1 - S) * (1 - T))[..., None] * c[0] + (S * (1 - T))[..., None] * c[1] \
        + (S * T)[..., None] * c[2] + ((1 - S) * T)[..., None] * c[3]
    nodes = P.reshape(-1, 2)
    elems = []
    for j in range(ny):
        for i in range(nx):
            n0 = j * (nx + 1) + i
            elems.append([n0, n0 + 1, n0 + nx + 2, n0 + nx + 1])
    m = Mesh2D(nodes, np.array(elems, int))
    m.check()
    return m


def rectangle(a: float, b: float, nx: int, ny: int, x0: float = 0.0, y0: float = 0.0) -> Mesh2D:
    """Malha regular a × b com nx × ny elementos."""
    return quad_region([(x0, y0), (x0 + a, y0), (x0 + a, y0 + b), (x0, y0 + b)], nx, ny)
