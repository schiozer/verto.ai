"""Chapa em estado plano (tensão ou deformação) — Q4 com modos incompatíveis (Wilson/Taylor, QM6).

Uso típico: vigas-parede, consolos, paredes, regiões D, aberturas em vigas.
GL por nó: [ux, uy]. Unidades: kN, m, kN/m² (tensões). Tração positiva.
O elemento QM6 (correção de Taylor) passa no patch test e não trava em flexão.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..model import ModelError
from .mesh import Mesh2D
from .q4 import GAUSS2, inverse_map, jacobian, shape
from .recovery import spr


def _Bc(dNxy):
    B = np.zeros((3, 8))
    B[0, 0::2] = dNxy[0]
    B[1, 1::2] = dNxy[1]
    B[2, 0::2] = dNxy[1]
    B[2, 1::2] = dNxy[0]
    return B


def _Bi(xy, xi, eta, det):
    """Modos incompatíveis 1−ξ², 1−η² com Jacobiano do centro (correção de Taylor)."""
    _, _, J0, det0 = jacobian(xy, 0.0, 0.0)
    dn = np.array([[-2 * xi, 0.0], [0.0, -2 * eta]])            # [d/dξ; d/dη] × [modo1, modo2]
    dxy = np.linalg.solve(J0, dn) * (det0 / det)
    B = np.zeros((3, 4))
    B[0, 0::2] = dxy[0]
    B[1, 1::2] = dxy[1]
    B[2, 0::2] = dxy[1]
    B[2, 1::2] = dxy[0]
    return B


@dataclass
class MembraneResult:
    model: "MembraneModel"
    d: np.ndarray
    R: np.ndarray
    K: sp.csr_matrix
    F: np.ndarray
    fixed: np.ndarray
    alpha: np.ndarray       # GL internos (modos incompatíveis) por elemento

    @property
    def u(self):
        return self.d.reshape(-1, 2)

    def stress_at(self, e, xi, eta):
        m = self.model
        conn = m.mesh.elems[e]
        xy = m.mesh.nodes[conn]
        _, dNxy, _, det = jacobian(xy, xi, eta)
        de = self.d[(2 * conn[:, None] + np.arange(2)).ravel()]
        return m.C @ (_Bc(dNxy) @ de + _Bi(xy, xi, eta, det) @ self.alpha[e])

    def gauss_values(self):
        mesh = self.model.mesh
        pts, sx, sy, txy = [], [], [], []
        for e, conn in enumerate(mesh.elems):
            xy = mesh.nodes[conn]
            for xi, eta in GAUSS2:
                N, _ = shape(xi, eta)
                pts.append(N @ xy)
                s = self.stress_at(e, xi, eta)
                sx.append(s[0]); sy.append(s[1]); txy.append(s[2])
        ne = len(mesh.elems)
        return np.array(pts).reshape(ne, 4, 2), {"sx": np.array(sx).reshape(ne, 4),
                                                 "sy": np.array(sy).reshape(ne, 4),
                                                 "txy": np.array(txy).reshape(ne, 4)}

    def nodal(self) -> dict:
        pts, vals = self.gauss_values()
        out = spr(self.model.mesh, pts, vals)
        c = (out["sx"] + out["sy"]) / 2
        r = np.sqrt(((out["sx"] - out["sy"]) / 2) ** 2 + out["txy"] ** 2)
        out["s1"], out["s2"] = c + r, c - r
        out["von_mises"] = np.sqrt(out["sx"] ** 2 - out["sx"] * out["sy"] + out["sy"] ** 2 + 3 * out["txy"] ** 2)
        return out

    def at(self, x, y) -> dict:
        mesh = self.model.mesh
        for e, conn in enumerate(mesh.elems):
            xy = mesh.nodes[conn]
            loc = inverse_map(xy, x, y)
            if loc is None:
                continue
            N, _ = shape(*loc)
            s = self.stress_at(e, *loc)
            return {"ux": float(N @ self.d[2 * conn]), "uy": float(N @ self.d[2 * conn + 1]),
                    "sx": s[0], "sy": s[1], "txy": s[2]}
        raise ValueError(f"Ponto ({x}, {y}) fora da malha.")


class MembraneModel:
    def __init__(self, mesh: Mesh2D, E: float, nu: float, t: float, plane: str = "stress",
                 name: str = "chapa"):
        mesh.check()
        self.mesh, self.E, self.nu, self.t, self.name = mesh, E, nu, t, name
        if plane == "stress":
            self.C = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        elif plane == "strain":
            c = E / ((1 + nu) * (1 - 2 * nu))
            self.C = c * np.array([[1 - nu, nu, 0], [nu, 1 - nu, 0], [0, 0, (1 - 2 * nu) / 2]])
        else:
            raise ModelError("plane deve ser 'stress' ou 'strain'.")
        n = mesh.n_nodes
        self.fixed = np.zeros(2 * n, bool)
        self.prescribed = np.zeros(2 * n)
        self.F = np.zeros(2 * n)
        self.body = np.zeros((len(mesh.elems), 2))      # força de volume [kN/m³]
        self.load_res = np.zeros(3)                      # ΣFx, ΣFy, ΣM (origem)
        self.hypotheses = [f"Estado plano de {'tensão' if plane == 'stress' else 'deformação'}, "
                           "material elástico-linear isotrópico, pequenos deslocamentos.",
                           "Elemento Q4 com modos incompatíveis (QM6, correção de Taylor)."]

    def fix(self, nodes, ux=True, uy=True, dx=0.0, dy=0.0):
        for n in np.atleast_1d(nodes):
            if ux:
                self.fixed[2 * n] = True
                self.prescribed[2 * n] = dx
            if uy:
                self.fixed[2 * n + 1] = True
                self.prescribed[2 * n + 1] = dy

    def nodal_load(self, node, Fx=0.0, Fy=0.0):
        self.F[2 * node] += Fx
        self.F[2 * node + 1] += Fy
        x, y = self.mesh.nodes[node]
        self.load_res += [Fx, Fy, x * Fy - y * Fx]

    def edge_load(self, nodes, tx=0.0, ty=0.0):
        """Carga distribuída na borda [kN/m de borda] entre nós consecutivos (ordenados ao longo da borda)."""
        nodes = np.asarray(nodes)
        P = self.mesh.nodes[nodes]
        d = P - P[0]
        dirv = d[-1] / np.linalg.norm(d[-1])
        order = np.argsort(d @ dirv)
        nodes, P = nodes[order], P[order]
        for k in range(len(nodes) - 1):
            L = np.linalg.norm(P[k + 1] - P[k])
            for n in (nodes[k], nodes[k + 1]):
                self.nodal_load(n, tx * L / 2, ty * L / 2)

    def body_force(self, bx=0.0, by=0.0, elements=None):
        """Força de volume [kN/m³] (peso próprio: by = −γ)."""
        idx = slice(None) if elements is None else np.atleast_1d(elements)
        self.body[idx] += (bx, by)

    def solve(self) -> MembraneResult:
        mesh = self.mesh
        n = 2 * mesh.n_nodes
        rows, cols, vals = [], [], []
        F = self.F.copy()
        cond = []
        load_res = self.load_res.copy()
        for e, conn in enumerate(mesh.elems):
            xy = mesh.nodes[conn]
            Kcc, Kci, Kii = np.zeros((8, 8)), np.zeros((8, 4)), np.zeros((4, 4))
            fe = np.zeros(8)
            for xi, eta in GAUSS2:
                N, dNxy, _, det = jacobian(xy, xi, eta)
                Bc, Bi = _Bc(dNxy), _Bi(xy, xi, eta, det)
                w = det * self.t
                Kcc += Bc.T @ self.C @ Bc * w
                Kci += Bc.T @ self.C @ Bi * w
                Kii += Bi.T @ self.C @ Bi * w
                if self.body[e].any():
                    fe[0::2] += N * self.body[e, 0] * w
                    fe[1::2] += N * self.body[e, 1] * w
                    X, Y = N @ xy
                    load_res += np.array([self.body[e, 0], self.body[e, 1],
                                          X * self.body[e, 1] - Y * self.body[e, 0]]) * w
            Kinv_ic = np.linalg.solve(Kii, Kci.T)
            k = Kcc - Kci @ Kinv_ic
            cond.append(Kinv_ic)
            dofs = (2 * conn[:, None] + np.arange(2)).ravel()
            r, c = np.meshgrid(dofs, dofs, indexing="ij")
            rows.append(r.ravel()); cols.append(c.ravel()); vals.append(k.ravel())
            F[dofs] += fe
        K = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
        free = ~self.fixed
        d = self.prescribed.copy()
        try:
            lu = spla.splu(K[free][:, free].tocsc())
        except RuntimeError as exc:
            raise ModelError("Matriz singular: chapa hipostática (verifique apoios).") from exc
        d[free] = lu.solve(F[free] - K[free][:, self.fixed] @ d[self.fixed])
        if not np.all(np.isfinite(d)):
            raise ModelError("Solução não finita: chapa hipostática.")
        R = np.zeros(n)
        R[self.fixed] = (K @ d - F)[self.fixed]
        alpha = np.array([-cond[e] @ d[(2 * conn[:, None] + np.arange(2)).ravel()]
                          for e, conn in enumerate(mesh.elems)])
        self._load_res_total = load_res
        return MembraneResult(self, d, R, K, F, self.fixed.copy(), alpha)


def check_membrane(res: MembraneResult, tol: float = 1e-8):
    from ..verification import Check

    K, d, F, R = res.K, res.d, res.F, res.R
    out = [Check("Simetria de K", float(abs(K - K.T).max() / abs(K).max()), 1e-10, "Maxwell-Betti")]
    free = ~res.fixed
    scale = max(np.abs(F).max(), np.abs(R).max(), 1e-12)
    out.append(Check("Resíduo K·d − F", float(np.abs((K @ d - F)[free]).max() / scale), tol, "equilíbrio nodal"))
    P = res.model.mesh.nodes
    Rx, Ry = R[0::2], R[1::2]
    reac = np.array([Rx.sum(), Ry.sum(), (P[:, 0] * Ry - P[:, 1] * Rx).sum()])
    lr = res.model._load_res_total
    Lc = max(np.ptp(P[:, 0]), np.ptp(P[:, 1]))
    tot = lr + reac
    ref = max(np.abs(lr[:2]).max(), np.abs(R).max(), 1e-12)
    out.append(Check("Equilíbrio global (ΣFx, ΣFy, ΣM)", float(max(abs(tot[0]), abs(tot[1]), abs(tot[2]) / Lc) / ref),
                     tol, "cargas + reações = 0"))
    U = 0.5 * d @ (K @ d)
    W = 0.5 * d @ (F + R)
    out.append(Check("Energia (U = W)", float(abs(U - W) / max(abs(U), 1e-30)), tol, "½dᵀKd = ½dᵀ(F+R)"))
    return out


def assert_membrane(res):
    bad = [c for c in check_membrane(res) if not c.ok]
    if bad:
        raise AssertionError("Verificações falharam:\n" + "\n".join(map(str, bad)))
