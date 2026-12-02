"""Método da rigidez direta para pórticos e treliças planas.

Recursos: rótulas (condensação estática), cargas distribuídas trapezoidais/parciais, cargas
concentradas na barra, temperatura (uniforme e gradiente), análise de 2ª ordem P-Δ (rigidez
geométrica, iterativa) e carga crítica de flambagem elástica (autovalor).

Convenções de esforços internos (seção a uma distância x do nó i, no eixo local):
  N > 0 tração;  V > 0 quando, na face direita do trecho [0, x], atua no sentido -y local;
  M > 0 traciona a face -y local (em viga i->j da esquerda p/ direita: positivo = tração embaixo).
Esforços de extremidade f_local = [N_i, V_i, M_i, N_j, V_j, M_j] são forças/momentos que os NÓS
exercem SOBRE o elemento, no sistema local (sinais vetoriais, não de esforço interno).
Deslocamentos ao longo da barra (u, v) são obtidos por integração EXATA de N/EA e M/EI
(quadratura de Gauss em trechos polinomiais), válida com rótulas, cargas e temperatura.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field

import numpy as np

from .model import Model, ModelError

_GX, _GW = np.polynomial.legendre.leggauss(3)   # exata até grau 5


class MechanismError(ModelError):
    """Estrutura hipostática ou mal condicionada (mecanismo)."""


class StabilityError(ModelError):
    """Análise de 2ª ordem não convergiu (carga próxima ou acima da crítica)."""


def _gauss(a: float, b: float):
    h = (b - a) / 2.0
    return h * _GX + (a + b) / 2.0, h * _GW


# ---------------------------------------------------------------- matrizes elementares
def k_local(kind: str, E: float, A: float, I: float, L: float) -> np.ndarray:
    k = np.zeros((6, 6))
    a = E * A / L
    k[0, 0] = k[3, 3] = a
    k[0, 3] = k[3, 0] = -a
    if kind == "truss":
        return k
    b, c, d, e = 12 * E * I / L**3, 6 * E * I / L**2, 4 * E * I / L, 2 * E * I / L
    k[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = np.array([
        [b, c, -b, c],
        [c, d, -c, e],
        [-b, -c, b, -c],
        [c, e, -c, d],
    ])
    return k


def kg_local(kind: str, N: float, L: float) -> np.ndarray:
    """Rigidez geométrica (consistente) — N > 0 tração."""
    kg = np.zeros((6, 6))
    if N == 0.0:
        return kg
    if kind == "truss":
        g = N / L
        kg[1, 1] = kg[4, 4] = g
        kg[1, 4] = kg[4, 1] = -g
        return kg
    g = N / (30.0 * L)
    kg[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = g * np.array([
        [36, 3 * L, -36, 3 * L],
        [3 * L, 4 * L**2, -3 * L, -L**2],
        [-36, -3 * L, 36, -3 * L],
        [3 * L, -L**2, -3 * L, 4 * L**2],
    ])
    return kg


def T_matrix(c: float, s: float) -> np.ndarray:
    r = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    T = np.zeros((6, 6))
    T[:3, :3] = r
    T[3:, 3:] = r
    return T


def _hermite(x: float, L: float):
    xi = x / L
    H = np.array([1 - 3 * xi**2 + 2 * xi**3, L * (xi - 2 * xi**2 + xi**3),
                  3 * xi**2 - 2 * xi**3, L * (-xi**2 + xi**3)])
    dH = np.array([(-6 * xi + 6 * xi**2) / L, 1 - 4 * xi + 3 * xi**2,
                   (6 * xi - 6 * xi**2) / L, -2 * xi + 3 * xi**2])
    return H, dH


def condense(k: np.ndarray, f: np.ndarray, rel: list[int]):
    """Condensação estática dos GL liberados (rótulas): retorna k e f com linhas/colunas nulas em rel."""
    if not rel:
        return k, f
    keep = [i for i in range(6) if i not in rel]
    krr = k[np.ix_(rel, rel)]
    kkr = k[np.ix_(keep, rel)]
    kc = np.zeros_like(k)
    fc = np.zeros_like(f)
    kc[np.ix_(keep, keep)] = k[np.ix_(keep, keep)] - kkr @ np.linalg.solve(krr, kkr.T)
    fc[keep] = f[keep] - kkr @ np.linalg.solve(krr, f[rel])
    return kc, fc


# ---------------------------------------------------------------- cargas locais
@dataclass
class LocalLoads:
    """Cargas de uma barra já no sistema local e já multiplicadas pelos fatores do caso/combinação."""
    segs: list = field(default_factory=list)     # (a, b, qx1, qy1, qx2, qy2)
    points: list = field(default_factory=list)   # (a, Px, Py, Mz)
    eps0: float = 0.0                            # deformação térmica livre α·ΔT
    kap0: float = 0.0                            # curvatura térmica livre (v'') = −α·ΔTg/h

    def scaled(self, f: float) -> "LocalLoads":
        return LocalLoads([(a, b, f * q1, f * q2, f * q3, f * q4) for a, b, q1, q2, q3, q4 in self.segs],
                          [(a, f * px, f * py, f * mz) for a, px, py, mz in self.points],
                          f * self.eps0, f * self.kap0)

    def __add__(self, o: "LocalLoads") -> "LocalLoads":
        return LocalLoads(self.segs + o.segs, self.points + o.points, self.eps0 + o.eps0, self.kap0 + o.kap0)

    def q(self, s: float) -> tuple[float, float]:
        qx = qy = 0.0
        for a, b, qx1, qy1, qx2, qy2 in self.segs:
            if a <= s <= b:
                t = (s - a) / (b - a)
                qx += qx1 + (qx2 - qx1) * t
                qy += qy1 + (qy2 - qy1) * t
        return qx, qy

    def totals(self) -> tuple[float, float, float]:
        """Resultantes locais (Fx, Fy, momento em torno do nó i)."""
        Fx = Fy = Mi = 0.0
        for a, b, qx1, qy1, qx2, qy2 in self.segs:
            xs, ws = _gauss(a, b)
            for x, w in zip(xs, ws):
                t = (x - a) / (b - a)
                qx, qy = qx1 + (qx2 - qx1) * t, qy1 + (qy2 - qy1) * t
                Fx += w * qx
                Fy += w * qy
                Mi += w * qy * x
        for a, px, py, mz in self.points:
            Fx += px
            Fy += py
            Mi += a * py + mz
        return Fx, Fy, Mi

    def breakpoints(self, L: float) -> list[float]:
        pts = {0.0, L}
        for a, b, *_ in self.segs:
            pts.update((a, b))
        for a, *_ in self.points:
            pts.add(a)
        return sorted(p for p in pts if 0.0 <= p <= L)


def equivalent_nodal_loads(kind: str, L: float, EA: float, EI: float, ld: LocalLoads) -> np.ndarray:
    """f_eq = ∫ Nᵀ q dx + Σ Nᵀ(a) P + termos térmicos (local, 6 GL)."""
    f = np.zeros(6)
    for a, b, qx1, qy1, qx2, qy2 in ld.segs:
        xs, ws = _gauss(a, b)
        for x, w in zip(xs, ws):
            t = (x - a) / (b - a)
            qx, qy = qx1 + (qx2 - qx1) * t, qy1 + (qy2 - qy1) * t
            xi = x / L
            f[0] += w * qx * (1 - xi)
            f[3] += w * qx * xi
            if kind == "frame":
                H, _ = _hermite(x, L)
                f[[1, 2, 4, 5]] += w * qy * H
            else:
                f[1] += w * qy * (1 - xi)
                f[4] += w * qy * xi
    for a, px, py, mz in ld.points:
        xi = a / L
        f[0] += px * (1 - xi)
        f[3] += px * xi
        if kind == "frame":
            H, dH = _hermite(a, L)
            f[[1, 2, 4, 5]] += py * H + mz * dH
        else:
            f[1] += py * (1 - xi) - mz / L
            f[4] += py * xi + mz / L
    f += EA * ld.eps0 * np.array([-1.0, 0, 0, 1.0, 0, 0])
    if kind == "frame":
        f += EI * ld.kap0 * np.array([0, 0, -1.0, 0, 0, 1.0])
    return f


# ---------------------------------------------------------------- resultados por barra
@dataclass
class ElementResult:
    id: str
    kind: str
    L: float
    c: float
    s: float
    E: float
    A: float
    I: float
    loads: LocalLoads
    d_local: np.ndarray       # [u_i, v_i, θ_i, u_j, v_j, θ_j] (θ = rotação do NÓ)
    f_local: np.ndarray       # esforços de extremidade (ver docstring do módulo)
    release_i: bool = False
    release_j: bool = False
    N_geo: float = 0.0        # normal usada na rigidez geométrica (P-Δ)

    # -------- esforços internos (escalares) --------
    def _N(self, x):
        n = -self.f_local[0]
        for a, b, qx1, _, qx2, _ in self.loads.segs:
            if x > a:
                xs, ws = _gauss(a, min(b, x))
                n -= sum(w * (qx1 + (qx2 - qx1) * (s - a) / (b - a)) for s, w in zip(xs, ws))
        return n - sum(px for a, px, _, _ in self.loads.points if a < x)

    def _V(self, x):
        v = self.f_local[1]
        for a, b, _, qy1, _, qy2 in self.loads.segs:
            if x > a:
                xs, ws = _gauss(a, min(b, x))
                v += sum(w * (qy1 + (qy2 - qy1) * (s - a) / (b - a)) for s, w in zip(xs, ws))
        return v + sum(py for a, _, py, _ in self.loads.points if a < x)

    def _M(self, x):
        """Momento; em 2ª ordem soma N·(v(x) − v_i) (efeito P-Δ dentro da barra, v de 1ª ordem)."""
        m = self._M1(x)
        if self.N_geo != 0.0:
            m += self.N_geo * (self._v(x) - self.d_local[1])
        return m

    def _M1(self, x):
        m = -self.f_local[2] + self.f_local[1] * x
        for a, b, _, qy1, _, qy2 in self.loads.segs:
            if x > a:
                xs, ws = _gauss(a, min(b, x))
                m += sum(w * (qy1 + (qy2 - qy1) * (s - a) / (b - a)) * (x - s) for s, w in zip(xs, ws))
        for a, _, py, mz in self.loads.points:
            if a < x:
                m += py * (x - a) - mz
        return m

    # integrais exatas por trechos -------------------------------------------
    def _pieces(self, x):
        bp = self.loads.breakpoints(self.L)
        out = []
        for p, q in zip(bp[:-1], bp[1:]):
            if p >= x:
                break
            out.append((p, min(q, x)))
        return out

    def _int(self, x, fun, kernel):
        tot = 0.0
        for p, q in self._pieces(x):
            xs, ws = _gauss(p, q)
            tot += sum(w * fun(s) * kernel(x, s) for s, w in zip(xs, ws))
        return tot

    def _curv(self, s):
        return self._M1(s) / (self.E * self.I) + self.loads.kap0

    def _strain(self, s):
        return self._N(s) / (self.E * self.A) + self.loads.eps0

    def _bending(self):
        return self.kind == "frame" or self.I > 0

    def _c1(self):
        J = self._int(self.L, self._curv, lambda x, s: x - s)
        return (self.d_local[4] - self.d_local[1] - J) / self.L

    def _u(self, x):
        return self.d_local[0] + self._int(x, self._strain, lambda x, s: 1.0)

    def _v(self, x):
        v1, v2 = self.d_local[1], self.d_local[4]
        if not self._bending():
            return v1 + (v2 - v1) * x / self.L
        return v1 + self._c1() * x + self._int(x, self._curv, lambda x, s: x - s)

    def _theta(self, x):
        if not self._bending():
            return (self.d_local[4] - self.d_local[1]) / self.L
        return self._c1() + self._int(x, self._curv, lambda x, s: 1.0)

    @staticmethod
    def _vec(fun, x):
        if np.ndim(x) == 0:
            return float(fun(float(x)))
        return np.array([fun(float(v)) for v in np.asarray(x)])

    def N(self, x):
        return self._vec(self._N, x)

    def V(self, x):
        return self._vec(self._V, x)

    def M(self, x):
        return self._vec(self._M, x)

    def u(self, x):
        """Deslocamento axial local."""
        return self._vec(self._u, x)

    def v(self, x):
        """Deslocamento transversal local (flecha)."""
        return self._vec(self._v, x)

    def theta(self, x):
        """Rotação da barra (dv/dx). Em extremidade com rótula difere da rotação do nó."""
        return self._vec(self._theta, x)

    # -------- estações e extremos --------
    def stations(self, n: int = 201) -> np.ndarray:
        L = self.L
        xs = set(np.linspace(0.0, L, n).tolist())
        eps = 1e-9 * L
        bp = self.loads.breakpoints(L)
        for p in bp:
            xs.update(v for v in (p - eps, p, p + eps) if 0.0 <= v <= L)
        for p, q in zip(bp[:-1], bp[1:]):     # V = 0 no trecho (V é polinômio de grau ≤ 2)
            tt = np.array([p + eps, (p + q) / 2, q - eps])
            coef = np.polyfit(tt, [self._V(t) for t in tt], 2)
            for r in np.roots(coef) if np.any(np.abs(coef) > 1e-14) else []:
                if abs(r.imag) < 1e-12 and p < r.real < q:
                    xs.add(float(r.real))
        return np.array(sorted(xs))

    def extremes(self) -> dict:
        xs = self.stations()
        out = {}
        for name, fun in (("N", self.N), ("V", self.V), ("M", self.M), ("v", self.v)):
            vals = fun(xs)
            i_max, i_min = int(np.argmax(vals)), int(np.argmin(vals))
            out[name] = {"max": float(vals[i_max]), "x_max": float(xs[i_max]),
                         "min": float(vals[i_min]), "x_min": float(xs[i_min])}
        return out


@dataclass
class Result:
    model: Model
    case: str
    dof_index: dict                  # nó -> (i_ux, i_uy, i_rz)
    K: np.ndarray                    # rigidez global (inclui molas e, em 2ª ordem, a geométrica)
    F: np.ndarray                    # cargas nodais + equivalentes (global)
    d: np.ndarray                    # deslocamentos globais
    restrained: np.ndarray           # máscara de GL restritos (inclui restrições automáticas)
    R: np.ndarray                    # reações de apoio (só GL restritos)
    spring_forces: np.ndarray        # forças das molas sobre a estrutura (-k·d)
    elements: dict[str, ElementResult]
    load_resultants: np.ndarray      # [ΣFx, ΣFy, ΣMz(origem)] das cargas aplicadas
    notes: list[str] = field(default_factory=list)
    cond: float = float("nan")
    second_order: bool = False
    iterations: int = 1
    factors: dict | None = None

    def displacement(self, node: str) -> np.ndarray:
        return self.d[list(self.dof_index[node])]

    def reaction(self, node: str) -> np.ndarray:
        idx = list(self.dof_index[node])
        return self.R[idx] + self.spring_forces[idx]


# ---------------------------------------------------------------- preparação
def _to_local(c, s, fx, fy, system):
    if system == "global":
        return c * fx + s * fy, -s * fx + c * fy
    return fx, fy


def _to_global(c, s, fx, fy, system):
    if system == "global":
        return fx, fy
    return c * fx - s * fy, s * fx + c * fy


def _prepare(model: Model, factors: dict[str, float] | None):
    """Converte cargas do modelo em LocalLoads por barra e calcula as resultantes globais."""
    fac = (lambda case: 1.0) if factors is None else (lambda case: factors.get(case, 0.0))
    loads = {eid: LocalLoads() for eid in model.elements}
    res = np.zeros(3)

    for ld in model.dist_loads:
        f = fac(ld.case)
        if f == 0.0:
            continue
        e = model.elements[ld.element]
        L, c, s = model.geometry(e)
        b = L if ld.b is None else ld.b
        qx2 = ld.qx if ld.qx2 is None else ld.qx2
        qy2 = ld.qy if ld.qy2 is None else ld.qy2
        x1l, y1l = _to_local(c, s, ld.qx, ld.qy, ld.system)
        x2l, y2l = _to_local(c, s, qx2, qy2, ld.system)
        loads[e.id].segs.append((ld.a, b, f * x1l, f * y1l, f * x2l, f * y2l))
        ni = model.nodes[e.ni]
        xs, ws = _gauss(ld.a, b)
        for xx, w in zip(xs, ws):
            t = (xx - ld.a) / (b - ld.a)
            gx, gy = _to_global(c, s, ld.qx + (qx2 - ld.qx) * t, ld.qy + (qy2 - ld.qy) * t, ld.system)
            X, Y = ni.x + c * xx, ni.y + s * xx
            res += f * w * np.array([gx, gy, X * gy - Y * gx])

    for ld in model.point_loads:
        f = fac(ld.case)
        if f == 0.0:
            continue
        e = model.elements[ld.element]
        L, c, s = model.geometry(e)
        pxl, pyl = _to_local(c, s, ld.Px, ld.Py, ld.system)
        loads[e.id].points.append((ld.a, f * pxl, f * pyl, f * ld.Mz))
        gx, gy = _to_global(c, s, ld.Px, ld.Py, ld.system)
        ni = model.nodes[e.ni]
        X, Y = ni.x + c * ld.a, ni.y + s * ld.a
        res += f * np.array([gx, gy, X * gy - Y * gx + ld.Mz])

    for ld in model.thermal_loads:
        f = fac(ld.case)
        if f == 0.0:
            continue
        e = model.elements[ld.element]
        al = e.material.alpha
        loads[e.id].eps0 += f * al * ld.dT
        if ld.dTg:
            loads[e.id].kap0 += -f * al * ld.dTg / e.section.h   # face +y mais quente -> v'' < 0

    nodal = []
    for ld in model.nodal_loads:
        f = fac(ld.case)
        if f == 0.0:
            continue
        n = model.nodes[ld.node]
        nodal.append((ld.node, f * np.array([ld.Fx, ld.Fy, ld.Mz])))
        res += f * np.array([ld.Fx, ld.Fy, n.x * ld.Fy - n.y * ld.Fx + ld.Mz])
    return loads, nodal, res


def _label(case, factors):
    if case is not None:
        return case
    if factors:
        return " + ".join(f"{v:g}·{k}" for k, v in factors.items())
    return "TODAS"


class _System:
    """Montagem reutilizável (1ª ordem, 2ª ordem e flambagem)."""

    def __init__(self, model: Model, factors: dict[str, float] | None):
        if not model.elements:
            raise ModelError("Modelo sem elementos.")
        self.model = model
        self.notes: list[str] = []
        self.node_ids = list(model.nodes)
        self.dof_index = {nid: (3 * i, 3 * i + 1, 3 * i + 2) for i, nid in enumerate(self.node_ids)}
        nd = 3 * len(self.node_ids)
        self.ndof = nd
        self.loads, nodal, self.load_res = _prepare(model, factors)

        rot_stiff = {nid: False for nid in self.node_ids}
        used = {nid: False for nid in self.node_ids}
        for e in model.elements.values():
            used[e.ni] = used[e.nj] = True
            if e.kind == "frame":
                rot_stiff[e.ni] |= not e.release_i
                rot_stiff[e.nj] |= not e.release_j
        for nid, u in used.items():
            if not u:
                raise ModelError(f"Nó '{nid}' não está ligado a nenhum elemento.")

        self.restrained = np.zeros(nd, bool)
        self.d0 = np.zeros(nd)
        self.springs = np.zeros(nd)
        self.Fn = np.zeros(nd)
        for nid, f in nodal:
            self.Fn[list(self.dof_index[nid])] += f
        for nid, n in model.nodes.items():
            idx = self.dof_index[nid]
            for j in range(3):
                self.restrained[idx[j]] = n.restraints[j]
                self.d0[idx[j]] = n.prescribed[j]
                self.springs[idx[j]] = n.springs[j]
            if not rot_stiff[nid] and not n.restraints[2] and n.springs[2] == 0.0:
                if abs(self.Fn[idx[2]]) > 0:
                    raise ModelError(f"Nó '{nid}': momento aplicado em nó sem rigidez à rotação "
                                     f"(só treliças/rótulas). Aplique o momento numa barra contínua.")
                self.restrained[idx[2]] = True
                self.notes.append(f"Nó {nid}: rotação restringida automaticamente (sem barra contínua no nó).")

        self.el = {}
        for e in model.elements.values():
            L, c, s = model.geometry(e)
            EA, EI = e.material.E * e.section.A, e.material.E * e.section.I
            kl = k_local(e.kind, e.material.E, e.section.A, e.section.I, L)
            fe = equivalent_nodal_loads(e.kind, L, EA, EI, self.loads[e.id])
            rel = ([2] if e.release_i else []) + ([5] if e.release_j else [])
            dofs = [*self.dof_index[e.ni], *self.dof_index[e.nj]]
            self.el[e.id] = dict(e=e, L=L, c=c, s=s, T=T_matrix(c, s), kl=kl, fe=fe, rel=rel, dofs=dofs)

    def assemble(self, Ngeo: dict[str, float] | None = None, geometric_only: bool = False):
        K = np.zeros((self.ndof, self.ndof))
        F = self.Fn.copy()
        cache = {}
        for eid, d in self.el.items():
            e, L = d["e"], d["L"]
            kg = kg_local(e.kind, Ngeo.get(eid, 0.0), L) if Ngeo else np.zeros((6, 6))
            ktot = kg if geometric_only else d["kl"] + kg
            if geometric_only:
                kc, fc = condense(d["kl"] + kg, d["fe"], d["rel"])
                kc0, _ = condense(d["kl"], d["fe"], d["rel"])
                kc = kc - kc0
            else:
                kc, fc = condense(ktot, d["fe"], d["rel"])
            T = d["T"]
            K[np.ix_(d["dofs"], d["dofs"])] += T.T @ kc @ T
            F[d["dofs"]] += T.T @ fc
            cache[eid] = (kc, fc)
        if not geometric_only:
            K[np.diag_indices(self.ndof)] += self.springs
        return K, F, cache

    def solve_linear(self, K, F, cond_limit):
        free = ~self.restrained
        d = self.d0.copy()
        cond = float("nan")
        if free.any():
            Kff = K[np.ix_(free, free)]
            cond = float(np.linalg.cond(Kff))
            if not np.isfinite(cond) or cond > cond_limit:
                w, vecs = np.linalg.eigh((Kff + Kff.T) / 2)
                vec = vecs[:, 0]
                free_ids = np.flatnonzero(free)
                top = free_ids[np.argsort(-np.abs(vec))[:4]]
                names = [f"{self.node_ids[g // 3]}.{('ux', 'uy', 'rz')[g % 3]}" for g in top]
                raise MechanismError(
                    f"Matriz de rigidez singular/mal condicionada (cond={cond:.2e}). "
                    f"Provável mecanismo envolvendo: {', '.join(names)}. Revise apoios, rótulas e vinculações.")
            rhs = F[free] - K[np.ix_(free, self.restrained)] @ d[self.restrained]
            d[free] = np.linalg.solve(Kff, rhs)
        return d, cond

    def element_results(self, d, cache, Ngeo=None):
        out = {}
        for eid, dd in self.el.items():
            e = dd["e"]
            kc, fc = cache[eid]
            dl = dd["T"] @ d[dd["dofs"]]
            fl = kc @ dl - fc
            out[eid] = ElementResult(eid, e.kind, dd["L"], dd["c"], dd["s"], e.material.E, e.section.A,
                                     e.section.I, self.loads[eid], dl, fl, e.release_i, e.release_j,
                                     (Ngeo or {}).get(eid, 0.0))
        return out


def solve(model: Model, case: str | None = None, factors: dict[str, float] | None = None,
          second_order: bool = False, tol: float = 1e-10, max_iter: int = 100,
          cond_limit: float = 1e12) -> Result:
    """Resolve o modelo.

    case:    nome de um caso de carga (fator 1, demais 0).
    factors: combinação direta {caso: fator}. Se ambos None, todas as cargas com fator 1.
    second_order: P-Δ com rigidez geométrica consistente, iterando a normal até convergir.
                  Em 2ª ordem não vale superposição: resolva cada combinação com `factors`.
    """
    if case is not None and factors is not None:
        raise ModelError("Informe 'case' ou 'factors', não ambos.")
    if case is not None:
        if case not in model.cases:
            raise ModelError(f"Caso '{case}' inexistente. Casos: {model.cases}")
        factors = {case: 1.0}
    sysm = _System(model, factors)

    K, F, cache = sysm.assemble()
    d, cond = sysm.solve_linear(K, F, cond_limit)
    els = sysm.element_results(d, cache)
    it = 1
    Ngeo = None
    if second_order:
        converged = False
        for it in range(2, max_iter + 2):
            Ngeo = {eid: float(er.N(er.L / 2)) for eid, er in els.items()}
            K, F, cache = sysm.assemble(Ngeo)
            free = ~sysm.restrained
            try:
                np.linalg.cholesky(K[np.ix_(free, free)])
            except np.linalg.LinAlgError as exc:
                raise StabilityError("Rigidez tangente K + Kg deixou de ser positiva definida: carga "
                                     "acima da crítica de flambagem (estrutura instável).") from exc
            try:
                d_new, cond = sysm.solve_linear(K, F, cond_limit)
            except MechanismError as exc:
                raise StabilityError(f"Perda de estabilidade em 2ª ordem: {exc}") from exc
            els = sysm.element_results(d_new, cache, Ngeo)
            delta = np.abs(d_new - d).max() / max(np.abs(d_new).max(), 1e-30)
            d = d_new
            if delta < tol:
                converged = True
                break
        if not converged:
            raise StabilityError(f"P-Δ não convergiu em {max_iter} iterações (carga próxima da crítica?).")
        # normal final consistente com a rigidez usada
        Ngeo_final = {eid: float(er.N(er.L / 2)) for eid, er in els.items()}
        if max(abs(Ngeo_final[k] - Ngeo[k]) for k in Ngeo) > 1e-6 * max(1.0, max(abs(v) for v in Ngeo.values())):
            sysm.notes.append("Aviso: normal final difere da usada na última rigidez geométrica.")
        sysm.notes.append(f"Análise de 2ª ordem P-Δ (rigidez geométrica consistente), {it} iterações.")

    free = ~sysm.restrained
    R = np.zeros(sysm.ndof)
    full = K @ d - F
    R[sysm.restrained] = full[sysm.restrained]
    spring_forces = -sysm.springs * d
    spring_forces[sysm.restrained] = 0.0  # mola em GL restrito já entra na reação
    _ = free
    return Result(model, _label(case, factors), sysm.dof_index, K, F, d, sysm.restrained, R, spring_forces,
                  els, sysm.load_res, sysm.notes, cond, second_order, it, factors)


def buckling(model: Model, case: str | None = None, factors: dict[str, float] | None = None,
             n_modes: int = 3) -> tuple[np.ndarray, np.ndarray, Result]:
    """Flambagem elástica linearizada: (K + λ·Kg(N)) φ = 0, N da análise linear da carga dada.

    Retorna (λ_cr crescentes, modos [ndof x n], resultado linear). Carga crítica = λ_cr × carga aplicada.
    Precisão depende da discretização: use ≥ 4 barras por membro comprimido.
    """
    import scipy.linalg as sl

    lin = solve(model, case=case, factors=factors)
    sysm = _System(model, None if (case is None and factors is None) else (factors or {case: 1.0}))
    Ngeo = {eid: float(er.N(er.L / 2)) for eid, er in lin.elements.items()}
    K, _, _ = sysm.assemble()
    Kg, _, _ = sysm.assemble(Ngeo, geometric_only=True)
    free = ~sysm.restrained
    A = K[np.ix_(free, free)]
    B = -Kg[np.ix_(free, free)]
    w, V = sl.eig(A, B)
    lam = np.real(w)
    ok = np.isfinite(lam) & (np.abs(np.imag(w)) < 1e-8 * np.maximum(1, np.abs(lam))) & (lam > 0)
    order = np.argsort(lam[ok])[:n_modes]
    lam_sel = lam[ok][order]
    modes = np.zeros((sysm.ndof, len(order)))
    modes[free, :] = np.real(V[:, ok][:, order])
    for j in range(modes.shape[1]):
        modes[:, j] /= np.abs(modes[:, j]).max()
    return lam_sel, modes, lin


def solve_cases(model: Model) -> dict[str, Result]:
    return {c: solve(model, case=c) for c in model.cases}


def combine(results: dict[str, Result], factors: dict[str, float], name: str | None = None) -> Result:
    """Superposição linear de casos já resolvidos (válida só em análise linear de 1ª ordem)."""
    keys = [k for k in factors if factors[k] != 0.0]
    if not keys:
        raise ModelError("Combinação vazia.")
    if any(results[k].second_order for k in keys):
        raise ModelError("Superposição não vale em 2ª ordem: use solve(model, factors=..., second_order=True).")
    model = results[keys[0]].model
    if any(any(v != 0.0 for v in n.prescribed) for n in model.nodes.values()):
        raise ModelError("Modelo com recalques prescritos: o recalque entra em todos os casos e seria "
                         "multiplicado pelos fatores. Use solve(model, factors=...) diretamente.")
    base = results[keys[0]]
    out = copy.copy(base)
    out.case = name or " + ".join(f"{factors[k]:g}·{k}" for k in keys)
    out.factors = {k: factors[k] for k in keys}
    out.F = sum(factors[k] * results[k].F for k in keys)
    out.d = sum(factors[k] * results[k].d for k in keys)
    out.R = sum(factors[k] * results[k].R for k in keys)
    out.spring_forces = sum(factors[k] * results[k].spring_forces for k in keys)
    out.load_resultants = sum(factors[k] * results[k].load_resultants for k in keys)
    out.notes = list(base.notes)
    out.elements = {}
    for eid, er in base.elements.items():
        ne = copy.copy(er)
        ld = LocalLoads()
        for k in keys:
            ld = ld + results[k].elements[eid].loads.scaled(factors[k])
        ne.loads = ld
        ne.d_local = sum(factors[k] * results[k].elements[eid].d_local for k in keys)
        ne.f_local = sum(factors[k] * results[k].elements[eid].f_local for k in keys)
        out.elements[eid] = ne
    return out
