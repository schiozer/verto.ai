"""Placa de Reissner-Mindlin — elemento MITC4 (Bathe & Dvorkin, 1985), livre de travamento por cortante.

Convenções (lajes):
  z para cima; GL por nó: [w, θx, θy], com θx ≈ ∂w/∂x e θy ≈ ∂w/∂y (rotações tipo "inclinação",
  NÃO vetores de rotação). Vetor de rotação: rx = θy, ry = −θx.
  Carga de superfície q > 0 para BAIXO (gravidade). Flecha reportada positiva para baixo.
  mx, my > 0 tracionam a face INFERIOR (momento positivo de laje); mxy momento volvente;
  momentos por unidade de largura [kN·m/m]; cortantes qx, qy [kN/m].
Unidades: kN, m.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..model import ModelError
from .mesh import Mesh2D
from .q4 import GAUSS2, inverse_map, jacobian, shape
from .recovery import spr

# pontos de amarração MITC4: (ξ, η) para e_ξz em A(0,−1), C(0,+1); e_ηz em D(−1,0), B(+1,0)
_TIE_XI = ((0.0, -1.0), (0.0, 1.0))
_TIE_ETA = ((-1.0, 0.0), (1.0, 0.0))


def _cov_shear_row(xy, xi, eta, which):
    """Linha (1x12) da deformação cortante covariante e_ξz (which=0) ou e_ηz (which=1)."""
    N, dN = shape(xi, eta)
    J = dN @ xy                          # [[x_ξ, y_ξ],[x_η, y_η]]
    row = np.zeros(12)
    row[0::3] = dN[which]                # ∂w/∂ξ ou ∂w/∂η
    row[1::3] = -N * J[which, 0]         # −θx·x_ξ
    row[2::3] = -N * J[which, 1]         # −θy·y_ξ
    return row


def mitc4_shear_B(xy, xi, eta):
    """B de cortante (2x12) cartesiano [γxz, γyz] pela interpolação MITC4."""
    eA, eC = (_cov_shear_row(xy, *p, 0) for p in _TIE_XI)
    eD, eB = (_cov_shear_row(xy, *p, 1) for p in _TIE_ETA)
    e_xi = 0.5 * (1 - eta) * eA + 0.5 * (1 + eta) * eC
    e_eta = 0.5 * (1 - xi) * eD + 0.5 * (1 + xi) * eB
    _, _, J, _ = jacobian(xy, xi, eta)
    return np.linalg.solve(J, np.vstack([e_xi, e_eta]))      # e = J γ


def bending_B(dNxy):
    B = np.zeros((3, 12))
    B[0, 1::3] = dNxy[0]
    B[1, 2::3] = dNxy[1]
    B[2, 1::3] = dNxy[1]
    B[2, 2::3] = dNxy[0]
    return B


@dataclass
class PlateResult:
    model: "PlateModel"
    d: np.ndarray
    R: np.ndarray
    K: sp.csr_matrix
    F: np.ndarray
    fixed: np.ndarray
    notes: list = field(default_factory=list)

    # ---- deslocamentos
    @property
    def w(self) -> np.ndarray:
        return self.d[0::3]

    @property
    def deflection(self) -> np.ndarray:
        """Flecha positiva para baixo, por nó [m]."""
        return -self.d[0::3]

    def element_dofs(self, e: int) -> np.ndarray:
        return (3 * self.model.mesh.elems[e][:, None] + np.arange(3)).ravel()

    # ---- esforços
    def resultants_at(self, e: int, xi: float, eta: float) -> dict:
        m = self.model
        xy = m.mesh.nodes[m.mesh.elems[e]]
        de = self.d[self.element_dofs(e)]
        _, dNxy, _, _ = jacobian(xy, xi, eta)
        mom = m.Db @ bending_B(dNxy) @ de
        q = m.Ds @ mitc4_shear_B(xy, xi, eta) @ de
        return {"mx": mom[0], "my": mom[1], "mxy": mom[2], "qx": q[0], "qy": q[1]}

    def element_centroid(self) -> dict:
        out = {k: np.zeros(len(self.model.mesh.elems)) for k in ("mx", "my", "mxy", "qx", "qy")}
        for e in range(len(self.model.mesh.elems)):
            r = self.resultants_at(e, 0.0, 0.0)
            for k in out:
                out[k][e] = r[k]
        return out

    def nodal(self, method: str = "spr") -> dict:
        """Esforços nos nós.

        method="spr": recuperação de Zienkiewicz-Zhu (ajuste por mínimos quadrados dos valores nos pontos
        de Gauss do patch de elementos do nó) — recomendada, melhor nas bordas (momentos negativos).
        method="media": média dos valores extrapolados para os cantos de cada elemento.
        """
        if method == "spr":
            return self._spr()
        mesh = self.model.mesh
        acc = {k: np.zeros(mesh.n_nodes) for k in ("mx", "my", "mxy", "qx", "qy")}
        cnt = np.zeros(mesh.n_nodes)
        corners = ((-1, -1), (1, -1), (1, 1), (-1, 1))
        for e, conn in enumerate(mesh.elems):
            for a, (xi, eta) in enumerate(corners):
                r = self.resultants_at(e, xi, eta)
                for k in acc:
                    acc[k][conn[a]] += r[k]
                cnt[conn[a]] += 1
        out = {k: v / cnt for k, v in acc.items()}
        out["m1"], out["m2"] = principal(out["mx"], out["my"], out["mxy"])
        return out

    def gauss_values(self):
        mesh = self.model.mesh
        pts, vals = [], {k: [] for k in ("mx", "my", "mxy", "qx", "qy")}
        for e, conn in enumerate(mesh.elems):
            xy = mesh.nodes[conn]
            for xi, eta in GAUSS2:
                N, _ = shape(xi, eta)
                pts.append(N @ xy)
                r = self.resultants_at(e, xi, eta)
                for k in vals:
                    vals[k].append(r[k])
        return np.array(pts).reshape(len(mesh.elems), 4, 2), {k: np.array(v).reshape(-1, 4) for k, v in vals.items()}

    def _spr(self) -> dict:
        pts, vals = self.gauss_values()
        out = spr(self.model.mesh, pts, vals)
        out["m1"], out["m2"] = principal(out["mx"], out["my"], out["mxy"])
        return out

    def at(self, x: float, y: float, recovered: bool = True) -> dict:
        """Flecha e esforços num ponto (x, y) qualquer.

        recovered=True (padrão): esforços interpolados do campo nodal recuperado por SPR (contínuo,
        mais preciso, inclusive sobre linhas de nós). False: valor bruto do elemento que contém o ponto.
        """
        e, loc = self.model._locate(x, y)
        conn = self.model.mesh.elems[e]
        N, _ = shape(*loc)
        if recovered:
            if getattr(self, "_nodal_cache", None) is None:
                self._nodal_cache = self.nodal()
            r = {k: float(N @ v[conn]) for k, v in self._nodal_cache.items() if k in ("mx", "my", "mxy", "qx", "qy")}
        else:
            r = self.resultants_at(e, *loc)
        r["deflection"] = float(-N @ self.d[3 * conn])
        return r

    def edge_distribution(self, nodes, normal) -> dict:
        """Esforços ao longo de uma borda APOIADA/ENGASTADA a partir das reações nodais (mais precisos que
        os momentos internos extrapolados).

        normal: normal externa da borda, ex. (-1, 0) para a borda x = xmin.
        Retorna posição s ao longo da borda, reação de apoio r [kN/m] (para cima +) — carga da laje
        na viga — e momento de engaste m [kN·m/m] (negativo = tração em cima).
        """
        mesh = self.model.mesh
        nodes = np.asarray(nodes)
        t = np.array([-normal[1], normal[0]], float)
        s = mesh.nodes[nodes] @ t
        order = np.argsort(s)
        nodes, s = nodes[order], s[order]
        trib = np.zeros(len(s))
        trib[:-1] += np.diff(s) / 2
        trib[1:] += np.diff(s) / 2
        Rz = self.R[3 * nodes]
        Rm = self.R[3 * nodes + 1] * normal[0] + self.R[3 * nodes + 2] * normal[1]
        return {"nodes": nodes, "s": s, "r": Rz / trib, "m": Rm / trib, "R_total": float(Rz.sum())}

    def reactions(self) -> dict:
        """Reações nos nós com GL restritos: Rz [kN] (para cima +) e momentos conjugados de θx, θy."""
        out = {}
        for n in np.unique(np.flatnonzero(self.fixed) // 3):
            out[int(n)] = self.R[3 * n:3 * n + 3].copy()
        return out


def principal(mx, my, mxy):
    c = (mx + my) / 2
    r = np.sqrt(((mx - my) / 2) ** 2 + mxy**2)
    return c + r, c - r


def _wa_scalar(mx, my, mxy):
    a = abs(mxy)
    # face inferior (momentos positivos)
    bx, by = mx + a, my + a
    if bx < 0:
        bx, by = 0.0, (my + a * a / abs(mx)) if mx != 0 else my
    elif by < 0:
        by, bx = 0.0, (mx + a * a / abs(my)) if my != 0 else mx
    # face superior (momentos negativos)
    tx, ty = mx - a, my - a
    if tx > 0:
        tx, ty = 0.0, (my - a * a / abs(mx)) if mx != 0 else my
    elif ty > 0:
        ty, tx = 0.0, (mx - a * a / abs(my)) if my != 0 else mx
    return max(bx, 0.0), max(by, 0.0), min(tx, 0.0), min(ty, 0.0)


def wood_armer(mx, my, mxy):
    """Momentos de dimensionamento de Wood-Armer (armadura ortogonal x-y).

    Retorna dict com mx_inf, my_inf (≥ 0, face inferior) e mx_sup, my_sup (≤ 0, face superior).
    Referência: Wood (1968), Armer (1968). Não normativo — a NBR 6118 deixa o critério ao projetista.
    """
    v = np.vectorize(_wa_scalar)(np.asarray(mx, float), np.asarray(my, float), np.asarray(mxy, float))
    return {"mx_inf": v[0], "my_inf": v[1], "mx_sup": v[2], "my_sup": v[3]}


class PlateModel:
    """Laje / placa em flexão sobre malha Q4."""

    def __init__(self, mesh: Mesh2D, E: float, nu: float, h: float, name: str = "placa",
                 shear_factor: float = 5.0 / 6.0):
        mesh.check()
        self.mesh, self.E, self.nu, self.h, self.name = mesh, float(E), float(nu), float(h), name
        D = E * h**3 / (12 * (1 - nu**2))
        self.D = D
        self.Db = D * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        G = E / (2 * (1 + nu))
        self.Ds = shear_factor * G * h * np.eye(2)
        n = mesh.n_nodes
        self.fixed = np.zeros(3 * n, bool)
        self.prescribed = np.zeros(3 * n)
        self.F = np.zeros(3 * n)
        self.springs = np.zeros(3 * n)             # molas nodais concentradas
        self.winkler = np.zeros(len(mesh.elems))   # coeficiente de recalque por elemento [kN/m³]
        self.pressure_el = np.zeros(len(mesh.elems))
        self.load_total = 0.0                      # resultante vertical das cargas (para baixo +)
        self.load_moment = np.zeros(2)             # Σ x·P, Σ y·P (para baixo +)
        self.hypotheses = [
            "Placa de Reissner-Mindlin (inclui deformação por cortante, fator 5/6), material elástico-linear isotrópico.",
            "Elemento MITC4 (Bathe-Dvorkin): sem travamento por cortante para placas finas.",
            "Pequenos deslocamentos; espessura constante por modelo.",
        ]

    # ---------------- vínculos ----------------
    def fix(self, nodes, w: bool = True, tx: bool = False, ty: bool = False) -> None:
        for n in np.atleast_1d(nodes):
            for j, f in enumerate((w, tx, ty)):
                if f:
                    self.fixed[3 * n + j] = True

    def edge(self, nodes, kind: str, direction: str) -> None:
        """Borda: kind 'apoiada' (w=0 e rotação ao longo da borda nula — "hard"), 'apoiada_soft' (só w=0),
        'engastada' (w e rotações nulos), 'livre'. direction: 'x' se a borda é paralela ao eixo x, 'y' se ao y."""
        if kind == "livre":
            return
        if kind == "engastada":
            self.fix(nodes, True, True, True)
        elif kind == "apoiada":
            self.fix(nodes, True, tx=(direction == "x"), ty=(direction == "y"))
        elif kind == "apoiada_soft":
            self.fix(nodes, True)
        else:
            raise ModelError(f"Tipo de borda '{kind}' inválido.")

    def rectangular_edges(self, x0: str, x1: str, y0: str, y1: str) -> None:
        """Atalho para placa retangular: tipos nas bordas x = xmin, x = xmax, y = ymin, y = ymax."""
        X, Y = self.mesh.nodes[:, 0], self.mesh.nodes[:, 1]
        tol = 1e-9 * max(np.ptp(X), np.ptp(Y))
        self.edge(np.flatnonzero(abs(X - X.min()) < tol), x0, "y")
        self.edge(np.flatnonzero(abs(X - X.max()) < tol), x1, "y")
        self.edge(np.flatnonzero(abs(Y - Y.min()) < tol), y0, "x")
        self.edge(np.flatnonzero(abs(Y - Y.max()) < tol), y1, "x")

    def column(self, x: float, y: float, k: float | None = None) -> int:
        """Apoio pontual (pilar) no nó mais próximo: rígido (k=None) ou mola vertical k [kN/m]."""
        n = self.mesh.closest(x, y)
        if k is None:
            self.fix(n, True)
        else:
            self.springs[3 * n] += k
        return n

    def elastic_foundation(self, k: float, elements=None) -> None:
        """Base elástica de Winkler (coeficiente de recalque k [kN/m³]) — radiers, sapatas corridas."""
        idx = slice(None) if elements is None else np.atleast_1d(elements)
        self.winkler[idx] = k

    # ---------------- cargas ----------------
    def pressure(self, q: float, elements=None) -> None:
        """Carga uniforme q [kN/m²] para baixo nos elementos indicados (todos se None)."""
        idx = np.arange(len(self.mesh.elems)) if elements is None else np.atleast_1d(elements)
        self.pressure_el[idx] += q
        areas = self.mesh.element_areas()
        for e in idx:
            cen = self.mesh.nodes[self.mesh.elems[e]].mean(axis=0)
            self.load_total += q * areas[e]
            self.load_moment += q * areas[e] * cen   # exato p/ paralelogramo; aprox. p/ quadrilátero geral

    def point_load(self, x: float, y: float, P: float) -> int:
        """Carga concentrada P [kN] para baixo, aplicada no nó mais próximo."""
        n = self.mesh.closest(x, y)
        self.F[3 * n] -= P
        self.load_total += P
        self.load_moment += P * self.mesh.nodes[n]
        return n

    def _locate(self, x: float, y: float):
        for e, conn in enumerate(self.mesh.elems):
            xy = self.mesh.nodes[conn]
            if not (xy[:, 0].min() - 1e-9 <= x <= xy[:, 0].max() + 1e-9 and
                    xy[:, 1].min() - 1e-9 <= y <= xy[:, 1].max() + 1e-9):
                continue
            loc = inverse_map(xy, x, y)
            if loc is not None:
                return e, loc
        raise ModelError(f"Ponto ({x}, {y}) fora da malha.")

    def point_load_anywhere(self, x: float, y: float, P: float) -> None:
        """Carga concentrada P [kN] para baixo em (x, y) qualquer — distribuída pelas funções de forma
        do elemento que contém o ponto (consistente, independe de existir nó no local)."""
        e, (xi, eta) = self._locate(x, y)
        N, _ = shape(xi, eta)
        self.F[3 * self.mesh.elems[e]] -= P * N
        self.load_total += P
        self.load_moment += P * np.array([x, y])

    def line_load(self, p: float, start, end, points_per_m: int = 200) -> None:
        """Carga linear p [kN/m] para baixo de start a end (ex.: parede sobre a laje). Independe da malha."""
        start, end = np.asarray(start, float), np.asarray(end, float)
        Lr = float(np.linalg.norm(end - start))
        npt = max(20, int(points_per_m * Lr))
        g, w = np.polynomial.legendre.leggauss(8)
        for k in range(npt):
            t0, t1 = k / npt, (k + 1) / npt
            for gi, wi in zip(g, w):
                t = (t1 - t0) / 2 * gi + (t0 + t1) / 2
                self.point_load_anywhere(*(start + t * (end - start)), p * Lr * wi * (t1 - t0) / 2)

    def elements_in(self, fn) -> np.ndarray:
        cen = self.mesh.nodes[self.mesh.elems].mean(axis=1)
        return np.flatnonzero(fn(cen[:, 0], cen[:, 1]))

    # ---------------- solução ----------------
    def element_matrices(self, e: int):
        xy = self.mesh.nodes[self.mesh.elems[e]]
        k = np.zeros((12, 12))
        f = np.zeros(12)
        for xi, eta in GAUSS2:
            N, dNxy, _, det = jacobian(xy, xi, eta)
            Bb = bending_B(dNxy)
            Bs = mitc4_shear_B(xy, xi, eta)
            k += (Bb.T @ self.Db @ Bb + Bs.T @ self.Ds @ Bs) * det
            if self.winkler[e]:
                k[np.ix_(range(0, 12, 3), range(0, 12, 3))] += self.winkler[e] * np.outer(N, N) * det
            f[0::3] -= self.pressure_el[e] * N * det
        return k, f

    def solve(self) -> PlateResult:
        n = 3 * self.mesh.n_nodes
        rows, cols, vals = [], [], []
        F = self.F.copy()
        for e, conn in enumerate(self.mesh.elems):
            k, f = self.element_matrices(e)
            dofs = (3 * conn[:, None] + np.arange(3)).ravel()
            r, c = np.meshgrid(dofs, dofs, indexing="ij")
            rows.append(r.ravel()); cols.append(c.ravel()); vals.append(k.ravel())
            F[dofs] += f
        K = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
        K = K + sp.diags(self.springs)
        free = ~self.fixed
        d = self.prescribed.copy()
        Kff = K[free][:, free].tocsc()
        rhs = F[free] - K[free][:, self.fixed] @ d[self.fixed]
        try:
            lu = spla.splu(Kff)
        except RuntimeError as exc:
            raise ModelError("Matriz singular: laje hipostática (verifique apoios).") from exc
        d[free] = lu.solve(rhs)
        if not np.all(np.isfinite(d)):
            raise ModelError("Solução não finita: laje hipostática (verifique apoios).")
        R = np.zeros(n)
        R[self.fixed] = (K @ d - F)[self.fixed]
        return PlateResult(self, d, R, K, F, self.fixed.copy())


# ---------------------------------------------------------------- verificações
def check_plate(res: PlateResult, tol: float = 1e-8):
    from ..verification import Check

    K, d, F, R = res.K, res.d, res.F, res.R
    m = res.model
    out = []
    asym = abs(K - K.T).max() / abs(K).max()
    out.append(Check("Simetria de K", float(asym), 1e-10, "Maxwell-Betti"))
    free = ~res.fixed
    scale = max(np.abs(F).max(), np.abs(R).max(), 1e-12)
    r = (K @ d - F)[free]
    out.append(Check("Resíduo K·d − F", float(np.abs(r).max() / scale), tol, "equilíbrio nodal"))
    # equilíbrio vertical: reações (apoios + molas nodais + base elástica) = carga total
    Rz = R[0::3].sum() - (m.springs[0::3] * d[0::3]).sum()
    wink = 0.0
    for e in np.flatnonzero(m.winkler):
        xy = m.mesh.nodes[m.mesh.elems[e]]
        for xi, eta in GAUSS2:
            N, _, _, det = jacobian(xy, xi, eta)
            wink += -m.winkler[e] * (N @ d[3 * m.mesh.elems[e]]) * det
    tot = Rz + wink - m.load_total
    out.append(Check("Equilíbrio vertical ΣRz = ΣP", float(abs(tot) / max(m.load_total, 1e-12)), tol,
                     "reações de apoio + molas + base elástica = carga aplicada"))
    U = 0.5 * d @ (K @ d)
    W = 0.5 * d @ (F + R)
    out.append(Check("Energia (U = W)", float(abs(U - W) / max(abs(U), 1e-30)), tol, "½dᵀKd = ½dᵀ(F+R)"))
    return out


def assert_plate(res: PlateResult):
    checks = check_plate(res)
    bad = [c for c in checks if not c.ok]
    if bad:
        raise AssertionError("Verificações falharam:\n" + "\n".join(map(str, bad)))
    return checks
