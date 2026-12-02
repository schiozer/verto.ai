"""Pórticos e treliças espaciais (3D) — método da rigidez direta, 1ª ordem, linear.

Unidades: kN, m, kN·m, kN/m².  Eixos globais X, Y horizontais e Z vertical (para cima).
GL por nó: ux, uy, uz, rx, ry, rz (regra da mão direita).

Eixos locais da barra:
  x — de ni para nj.
  y — no plano vertical que contém a barra, apontando "para cima" (componente de +Z).
      Barra vertical: y = +X global.  Opcional: 'roll' (graus) gira y e z em torno de x.
  z — x × y.
Seção: Iz = inércia para flexão no plano x-y (carga em y local; "eixo forte" de viga com h em y),
       Iy = inércia para flexão no plano x-z, J = constante de torção.

Esforços internos (seção x a partir de ni):
  N  > 0 tração;  T = momento torçor (vetor em +x na face positiva);
  Vy = f_y,i + ∫q_y,  Vz = f_z,i + ∫q_z   (mesma convenção de "cortante de viga" do 2D);
  Mz > 0 traciona a face −y (equivalente ao M do 2D);  My = vetor +y na face positiva.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .model import Material, ModelError
from .solver import MechanismError

DOF = ("ux", "uy", "uz", "rx", "ry", "rz")


@dataclass
class Section3D:
    name: str
    A: float
    Iy: float
    Iz: float
    J: float

    @classmethod
    def rectangle(cls, b: float, h: float, name: str | None = None) -> "Section3D":
        """b na direção z local, h na direção y local. J por Roark (seção retangular maciça)."""
        a, c = max(b, h), min(b, h)
        J = a * c**3 * (1 / 3 - 0.21 * (c / a) * (1 - (c / a) ** 4 / 12))
        return cls(name or f"Ret {b*100:.0f}x{h*100:.0f}", b * h, h * b**3 / 12, b * h**3 / 12, J)

    @classmethod
    def circle(cls, d: float, name: str | None = None) -> "Section3D":
        I = math.pi * d**4 / 64
        return cls(name or f"Circ Ø{d*100:.0f}", math.pi * d**2 / 4, I, I, 2 * I)


@dataclass
class Node3D:
    id: str
    x: float
    y: float
    z: float
    restraints: list = field(default_factory=lambda: [False] * 6)
    springs: list = field(default_factory=lambda: [0.0] * 6)
    prescribed: list = field(default_factory=lambda: [0.0] * 6)


@dataclass
class Element3D:
    id: str
    ni: str
    nj: str
    material: Material
    section: Section3D
    kind: str = "frame"
    roll: float = 0.0


class Model3D:
    def __init__(self, name: str = "modelo 3D"):
        self.name = name
        self.nodes: dict[str, Node3D] = {}
        self.elements: dict[str, Element3D] = {}
        self.nodal_loads: list = []   # (node, [6], case)
        self.dist_loads: list = []    # (element, (qx,qy,qz), system, case)
        self.hypotheses = ["Elástico-linear, 1ª ordem, Euler-Bernoulli, torção de Saint-Venant (sem empenamento)."]

    def node(self, id, x, y, z):
        if id in self.nodes:
            raise ModelError(f"Nó '{id}' duplicado.")
        self.nodes[id] = Node3D(id, float(x), float(y), float(z))
        return self.nodes[id]

    def element(self, id, ni, nj, material, section, kind="frame", roll=0.0):
        if id in self.elements:
            raise ModelError(f"Elemento '{id}' duplicado.")
        for n in (ni, nj):
            if n not in self.nodes:
                raise ModelError(f"Elemento '{id}': nó '{n}' inexistente.")
        if kind not in ("frame", "truss"):
            raise ModelError(f"Elemento '{id}': tipo inválido.")
        e = Element3D(id, ni, nj, material, section, kind, roll)
        if self.axes(e)[0] <= 0:
            raise ModelError(f"Elemento '{id}' com comprimento nulo.")
        self.elements[id] = e
        return e

    def axes(self, e: Element3D):
        a, b = self.nodes[e.ni], self.nodes[e.nj]
        v = np.array([b.x - a.x, b.y - a.y, b.z - a.z])
        L = float(np.linalg.norm(v))
        if L == 0:
            return 0.0, None
        ex = v / L
        aux = np.array([0.0, 0.0, 1.0]) if abs(ex[2]) < 0.999999 else np.array([1.0, 0.0, 0.0])
        ey = aux - aux.dot(ex) * ex
        ey /= np.linalg.norm(ey)
        ez = np.cross(ex, ey)
        if e.roll:
            t = math.radians(e.roll)
            ey, ez = math.cos(t) * ey + math.sin(t) * ez, -math.sin(t) * ey + math.cos(t) * ez
        return L, np.vstack([ex, ey, ez])

    def support(self, node, ux=False, uy=False, uz=False, rx=False, ry=False, rz=False,
                springs=None, prescribed=None):
        n = self.nodes[node]
        n.restraints = [bool(v) for v in (ux, uy, uz, rx, ry, rz)]
        n.springs = list(springs or [0.0] * 6)
        n.prescribed = list(prescribed or [0.0] * 6)

    def fixed(self, node):
        self.support(node, *([True] * 6))

    def pinned(self, node):
        self.support(node, True, True, True)

    def load_node(self, node, Fx=0.0, Fy=0.0, Fz=0.0, Mx=0.0, My=0.0, Mz=0.0, case="G"):
        if node not in self.nodes:
            raise ModelError(f"Carga em nó inexistente '{node}'.")
        self.nodal_loads.append((node, np.array([Fx, Fy, Fz, Mx, My, Mz], float), case))

    def load_element(self, element, qx=0.0, qy=0.0, qz=0.0, system="local", case="G"):
        """Carga uniforme em toda a barra, por metro de barra."""
        if element not in self.elements:
            raise ModelError(f"Carga em elemento inexistente '{element}'.")
        if system not in ("local", "global"):
            raise ModelError("system deve ser 'local' ou 'global'.")
        self.dist_loads.append((element, np.array([qx, qy, qz], float), system, case))

    @property
    def cases(self):
        out = []
        for ld in [*self.nodal_loads, *self.dist_loads]:
            if ld[-1] not in out:
                out.append(ld[-1])
        return out


def k_local_3d(kind, E, G, A, Iy, Iz, J, L):
    k = np.zeros((12, 12))
    a = E * A / L
    k[0, 0] = k[6, 6] = a
    k[0, 6] = k[6, 0] = -a
    if kind == "truss":
        return k
    t = G * J / L
    k[3, 3] = k[9, 9] = t
    k[3, 9] = k[9, 3] = -t
    # flexão no plano x-y (Iz): v, θz
    b, c, d, e = 12 * E * Iz / L**3, 6 * E * Iz / L**2, 4 * E * Iz / L, 2 * E * Iz / L
    idx = [1, 5, 7, 11]
    k[np.ix_(idx, idx)] = [[b, c, -b, c], [c, d, -c, e], [-b, -c, b, -c], [c, e, -c, d]]
    # flexão no plano x-z (Iy): w, θy  (w' = −θy)
    b, c, d, e = 12 * E * Iy / L**3, 6 * E * Iy / L**2, 4 * E * Iy / L, 2 * E * Iy / L
    idx = [2, 4, 8, 10]
    k[np.ix_(idx, idx)] = [[b, -c, -b, -c], [-c, d, c, e], [-b, c, b, c], [-c, e, c, d]]
    return k


def equivalent_3d(kind, q, L):
    qx, qy, qz = q
    if kind == "truss":
        return np.array([qx, qy, qz, 0, 0, 0, qx, qy, qz, 0, 0, 0], float) * L / 2
    return np.array([qx * L / 2, qy * L / 2, qz * L / 2, 0, -qz * L**2 / 12, qy * L**2 / 12,
                     qx * L / 2, qy * L / 2, qz * L / 2, 0, qz * L**2 / 12, -qy * L**2 / 12])


@dataclass
class ElementResult3D:
    id: str
    kind: str
    L: float
    axes: np.ndarray
    E: float
    G: float
    A: float
    Iy: float
    Iz: float
    J: float
    q: np.ndarray
    d_local: np.ndarray
    f_local: np.ndarray

    def N(self, x):
        return -self.f_local[0] - self.q[0] * np.asarray(x, float)

    def Vy(self, x):
        return self.f_local[1] + self.q[1] * np.asarray(x, float)

    def Vz(self, x):
        return self.f_local[2] + self.q[2] * np.asarray(x, float)

    def T(self, x):
        return -self.f_local[3] + 0.0 * np.asarray(x, float)

    def Mz(self, x):
        x = np.asarray(x, float)
        return -self.f_local[5] + self.f_local[1] * x + self.q[1] * x**2 / 2

    def My(self, x):
        x = np.asarray(x, float)
        return -self.f_local[4] - self.f_local[2] * x - self.q[2] * x**2 / 2

    def _herm(self, x):
        L = self.L
        xi = np.asarray(x, float) / L
        return (1 - 3 * xi**2 + 2 * xi**3, L * (xi - 2 * xi**2 + xi**3), 3 * xi**2 - 2 * xi**3,
                L * (-xi**2 + xi**3))

    def v(self, x):
        d, L = self.d_local, self.L
        if self.kind == "truss":
            return d[1] + (d[7] - d[1]) * np.asarray(x, float) / L
        H1, H2, H3, H4 = self._herm(x)
        x = np.asarray(x, float)
        return H1 * d[1] + H2 * d[5] + H3 * d[7] + H4 * d[11] + self.q[1] * x**2 * (L - x) ** 2 / (24 * self.E * self.Iz)

    def w(self, x):
        d, L = self.d_local, self.L
        if self.kind == "truss":
            return d[2] + (d[8] - d[2]) * np.asarray(x, float) / L
        H1, H2, H3, H4 = self._herm(x)
        x = np.asarray(x, float)
        return H1 * d[2] - H2 * d[4] + H3 * d[8] - H4 * d[10] + self.q[2] * x**2 * (L - x) ** 2 / (24 * self.E * self.Iy)

    def extremes(self, n: int = 201) -> dict:
        xs = np.linspace(0, self.L, n)
        out = {}
        for name in ("N", "Vy", "Vz", "T", "My", "Mz", "v", "w"):
            vals = np.broadcast_to(getattr(self, name)(xs), xs.shape)
            out[name] = {"max": float(vals.max()), "x_max": float(xs[vals.argmax()]),
                         "min": float(vals.min()), "x_min": float(xs[vals.argmin()])}
        return out


@dataclass
class Result3D:
    model: Model3D
    case: str
    dof_index: dict
    K: np.ndarray
    F: np.ndarray
    d: np.ndarray
    restrained: np.ndarray
    R: np.ndarray
    spring_forces: np.ndarray
    elements: dict
    load_resultants: np.ndarray   # [ΣFx, ΣFy, ΣFz, ΣMx, ΣMy, ΣMz] (origem)
    notes: list
    cond: float

    def displacement(self, node):
        return self.d[list(self.dof_index[node])]

    def reaction(self, node):
        idx = list(self.dof_index[node])
        return self.R[idx] + self.spring_forces[idx]


def solve3d(model: Model3D, case: str | None = None, factors: dict | None = None,
            cond_limit: float = 1e13) -> Result3D:
    if not model.elements:
        raise ModelError("Modelo sem elementos.")
    if case is not None:
        factors = {case: 1.0}
    fac = (lambda c: 1.0) if factors is None else (lambda c: factors.get(c, 0.0))
    label = case or ("+".join(f"{v:g}·{k}" for k, v in factors.items()) if factors else "TODAS")
    ids = list(model.nodes)
    dof_index = {nid: tuple(range(6 * i, 6 * i + 6)) for i, nid in enumerate(ids)}
    nd = 6 * len(ids)
    notes = []

    kinds = {nid: set() for nid in ids}
    for e in model.elements.values():
        kinds[e.ni].add(e.kind)
        kinds[e.nj].add(e.kind)

    K = np.zeros((nd, nd))
    F = np.zeros(nd)
    restrained = np.zeros(nd, bool)
    d = np.zeros(nd)
    springs = np.zeros(nd)
    for nid, n in model.nodes.items():
        if not kinds[nid]:
            raise ModelError(f"Nó '{nid}' não está ligado a nenhum elemento.")
        idx = dof_index[nid]
        for j in range(6):
            restrained[idx[j]] = n.restraints[j]
            d[idx[j]] = n.prescribed[j]
            springs[idx[j]] = n.springs[j]
        if kinds[nid] == {"truss"}:
            for j in (3, 4, 5):
                if not n.restraints[j]:
                    restrained[idx[j]] = True
            notes.append(f"Nó {nid}: rotações restringidas automaticamente (só barras de treliça).")

    qloc = {eid: np.zeros(3) for eid in model.elements}
    res = np.zeros(6)
    for eid, q, system, c in model.dist_loads:
        f = fac(c)
        if f == 0.0:
            continue
        e = model.elements[eid]
        L, r = model.axes(e)
        ql = r @ q if system == "global" else q
        qg = q if system == "global" else r.T @ q
        qloc[eid] += f * ql
        a, b = model.nodes[e.ni], model.nodes[e.nj]
        pm = np.array([(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2])
        Fg = f * qg * L
        res += np.r_[Fg, np.cross(pm, Fg)]

    cache = {}
    for e in model.elements.values():
        L, r = model.axes(e)
        T = np.kron(np.eye(4), r)
        s = e.section
        kl = k_local_3d(e.kind, e.material.E, e.material.G, s.A, s.Iy, s.Iz, s.J, L)
        fe = equivalent_3d(e.kind, qloc[e.id], L)
        dofs = [*dof_index[e.ni], *dof_index[e.nj]]
        K[np.ix_(dofs, dofs)] += T.T @ kl @ T
        F[dofs] += T.T @ fe
        cache[e.id] = (L, r, T, kl, fe, dofs)

    for nid, vals, c in model.nodal_loads:
        f = fac(c)
        if f == 0.0:
            continue
        F[list(dof_index[nid])] += f * vals
        n = model.nodes[nid]
        res += f * np.r_[vals[:3], np.cross([n.x, n.y, n.z], vals[:3]) + vals[3:]]

    K[np.diag_indices(nd)] += springs
    free = ~restrained
    cond = float("nan")
    if free.any():
        Kff = K[np.ix_(free, free)]
        cond = float(np.linalg.cond(Kff))
        if not np.isfinite(cond) or cond > cond_limit:
            w, vecs = np.linalg.eigh(Kff)
            fid = np.flatnonzero(free)[np.argsort(-np.abs(vecs[:, 0]))[:4]]
            names = [f"{ids[g // 6]}.{DOF[g % 6]}" for g in fid]
            raise MechanismError(f"K singular/mal condicionada (cond={cond:.2e}); mecanismo provável em: "
                                 f"{', '.join(names)}.")
        d[free] = np.linalg.solve(Kff, F[free] - K[np.ix_(free, restrained)] @ d[restrained])
    R = np.zeros(nd)
    R[restrained] = (K @ d - F)[restrained]
    sf = -springs * d
    sf[restrained] = 0.0
    els = {}
    for e in model.elements.values():
        L, r, T, kl, fe, dofs = cache[e.id]
        dl = T @ d[dofs]
        s = e.section
        els[e.id] = ElementResult3D(e.id, e.kind, L, r, e.material.E, e.material.G, s.A, s.Iy, s.Iz, s.J,
                                    qloc[e.id], dl, kl @ dl - fe)
    return Result3D(model, label, dof_index, K, F, d, restrained, R, sf, els, res, notes, cond)


def check_all3d(res: Result3D, tol: float = 1e-8):
    """Simetria, resíduo, equilíbrio global (6 componentes), equilíbrio por barra e energia."""
    from .verification import Check

    K, d, F = res.K, res.d, res.F
    scale = max(np.abs(F).max(initial=0), np.abs(res.R).max(initial=0), 1e-12)
    out = [Check("Simetria de K", float(np.abs(K - K.T).max() / np.abs(K).max()), 1e-10, "Maxwell-Betti")]
    free = ~res.restrained
    out.append(Check("Resíduo K·d − F", float(np.abs((K @ d - F)[free]).max(initial=0) / scale), tol,
                     "equilíbrio nodal"))
    m = res.model
    tot = res.load_resultants.copy()
    absr = 0.0
    for nid, idx in res.dof_index.items():
        n = m.nodes[nid]
        rv = res.R[list(idx)] + res.spring_forces[list(idx)]
        tot += np.r_[rv[:3], np.cross([n.x, n.y, n.z], rv[:3]) + rv[3:]]
        absr = max(absr, np.abs(rv[:3]).max())
    Lmax = max(r.L for r in res.elements.values())
    ref = max(np.abs(res.load_resultants[:3]).max(), absr, 1e-12)
    out.append(Check("Equilíbrio global (6 componentes)",
                     float(max(np.abs(tot[:3]).max(), np.abs(tot[3:]).max() / Lmax) / ref), tol,
                     "cargas + reações = 0"))
    worst = 0.0
    for er in res.elements.values():
        f, L, q = er.f_local, er.L, er.q
        eqs = [f[0] + f[6] + q[0] * L, f[1] + f[7] + q[1] * L, f[2] + f[8] + q[2] * L,
               (f[3] + f[9]) / L, (f[4] + f[10] - L * f[8] - q[2] * L**2 / 2) / L,
               (f[5] + f[11] + L * f[7] + q[1] * L**2 / 2) / L]
        r = max(np.abs(f).max(), np.abs(q).max() * L, 1e-12)
        worst = max(worst, max(abs(v) for v in eqs) / r)
    out.append(Check("Equilíbrio de cada barra", worst, tol, "6 equações por barra"))
    U = 0.5 * d @ K @ d
    W = 0.5 * d @ (F + res.R)
    out.append(Check("Energia (U = W)", float(abs(U - W) / max(abs(U), abs(W), 1e-30)), tol, "½dᵀKd = ½dᵀ(F+R)"))
    return out


def assert_all3d(res: Result3D):
    checks = check_all3d(res)
    bad = [c for c in checks if not c.ok]
    if bad:
        raise AssertionError("Verificações falharam:\n" + "\n".join(map(str, bad)))
    return checks
