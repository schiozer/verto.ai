"""Método da rigidez direta para pórticos e treliças planas (1ª ordem, linear).

Convenções de esforços internos (seção a uma distância x do nó i, no eixo local):
  N > 0 tração;  V > 0 quando, na face direita do trecho [0, x], atua no sentido -y local;
  M > 0 traciona a face -y local (em viga horizontal i->j da esquerda p/ direita: positivo = tração embaixo).
Esforços de extremidade f_local = [N_i, V_i, M_i, N_j, V_j, M_j] são forças/momentos que os NÓS
exercem SOBRE o elemento, no sistema local (sinais vetoriais, não de esforço interno).
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field

import numpy as np

from .model import Model, ModelError


class MechanismError(ModelError):
    """Estrutura hipostática ou mal condicionada (mecanismo)."""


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


def T_matrix(c: float, s: float) -> np.ndarray:
    r = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    T = np.zeros((6, 6))
    T[:3, :3] = r
    T[3:, 3:] = r
    return T


def equivalent_nodal_loads(kind: str, qx: float, qy: float, L: float) -> np.ndarray:
    """Cargas nodais equivalentes (local) de carga uniforme qx, qy."""
    if kind == "truss":
        return np.array([qx * L / 2, qy * L / 2, 0.0, qx * L / 2, qy * L / 2, 0.0])
    return np.array([qx * L / 2, qy * L / 2, qy * L**2 / 12, qx * L / 2, qy * L / 2, -qy * L**2 / 12])


# ---------------------------------------------------------------- resultados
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
    qx: float               # carga uniforme local total (axial)
    qy: float               # carga uniforme local total (transversal)
    d_local: np.ndarray     # [u_i, v_i, θ_i, u_j, v_j, θ_j]
    f_local: np.ndarray     # esforços de extremidade (ver docstring do módulo)

    # esforços internos ------------------------------------------------
    def N(self, x):
        return -self.f_local[0] - self.qx * np.asarray(x, float)

    def V(self, x):
        return self.f_local[1] + self.qy * np.asarray(x, float)

    def M(self, x):
        x = np.asarray(x, float)
        return -self.f_local[2] + self.f_local[1] * x + self.qy * x**2 / 2

    # deslocamentos locais -------------------------------------------------
    def u(self, x):
        x = np.asarray(x, float)
        u1, u2 = self.d_local[0], self.d_local[3]
        EA = self.E * self.A
        return u1 + (u2 - u1) * x / self.L + self.qx * x * (self.L - x) / (2 * EA)

    def v(self, x):
        x = np.asarray(x, float)
        L, q = self.L, self.qy
        v1, t1, v2, t2 = self.d_local[[1, 2, 4, 5]]
        if self.kind == "truss":
            base = v1 + (v2 - v1) * x / L
            part = q * x * (L**3 - 2 * L * x**2 + x**3) / (24 * self.E * self.I) if self.I > 0 else 0.0
            return base + part
        xi = x / L
        H1 = 1 - 3 * xi**2 + 2 * xi**3
        H2 = L * (xi - 2 * xi**2 + xi**3)
        H3 = 3 * xi**2 - 2 * xi**3
        H4 = L * (-xi**2 + xi**3)
        return H1 * v1 + H2 * t1 + H3 * v2 + H4 * t2 + q * x**2 * (L - x) ** 2 / (24 * self.E * self.I)

    def stations(self, n: int = 201) -> np.ndarray:
        xs = list(np.linspace(0.0, self.L, n))
        if abs(self.qy) > 0:  # ponto de cortante nulo (momento extremo)
            x0 = -self.f_local[1] / self.qy
            if 0 < x0 < self.L:
                xs.append(x0)
        return np.array(sorted(xs))

    def extremes(self) -> dict:
        xs = self.stations()
        out = {}
        for name, fun in (("N", self.N), ("V", self.V), ("M", self.M), ("v", self.v)):
            vals = np.broadcast_to(fun(xs), xs.shape)
            i_max, i_min = int(np.argmax(vals)), int(np.argmin(vals))
            out[name] = {"max": float(vals[i_max]), "x_max": float(xs[i_max]),
                         "min": float(vals[i_min]), "x_min": float(xs[i_min])}
        return out


@dataclass
class Result:
    model: Model
    case: str
    dof_index: dict                  # nó -> (i_ux, i_uy, i_rz)
    K: np.ndarray                    # rigidez global (inclui molas)
    F: np.ndarray                    # cargas nodais + equivalentes (global)
    d: np.ndarray                    # deslocamentos globais
    restrained: np.ndarray           # máscara de GL restritos (inclui restrições automáticas)
    R: np.ndarray                    # reações de apoio (só GL restritos)
    spring_forces: np.ndarray        # forças das molas sobre a estrutura (-k·d)
    elements: dict[str, ElementResult]
    load_resultants: np.ndarray      # [ΣFx, ΣFy, ΣMz(origem)] das cargas aplicadas
    notes: list[str] = field(default_factory=list)
    cond: float = float("nan")

    def displacement(self, node: str) -> np.ndarray:
        return self.d[list(self.dof_index[node])]

    def reaction(self, node: str) -> np.ndarray:
        idx = list(self.dof_index[node])
        return self.R[idx] + self.spring_forces[idx]


# ---------------------------------------------------------------- montagem e solução
def _local_loads(model: Model, case_factors: dict[str, float] | None):
    """Soma das cargas distribuídas por elemento, no sistema local, e resultantes globais."""
    q = {eid: [0.0, 0.0] for eid in model.elements}
    res = np.zeros(3)
    for ld in model.dist_loads:
        f = 1.0 if case_factors is None else case_factors.get(ld.case, 0.0)
        if f == 0.0:
            continue
        e = model.elements[ld.element]
        L, c, s = model.geometry(e)
        if ld.system == "global":
            qxl, qyl = c * ld.qx + s * ld.qy, -s * ld.qx + c * ld.qy
            qXg, qYg = ld.qx, ld.qy
        else:
            qxl, qyl = ld.qx, ld.qy
            qXg, qYg = c * ld.qx - s * ld.qy, s * ld.qx + c * ld.qy
        q[e.id][0] += f * qxl
        q[e.id][1] += f * qyl
        a, b = model.nodes[e.ni], model.nodes[e.nj]
        xm, ym = (a.x + b.x) / 2, (a.y + b.y) / 2
        Fx, Fy = f * qXg * L, f * qYg * L
        res += [Fx, Fy, xm * Fy - ym * Fx]
    return q, res


def solve(model: Model, case: str | None = None, factors: dict[str, float] | None = None,
          cond_limit: float = 1e12) -> Result:
    """Resolve o modelo.

    case:    nome de um caso de carga (fator 1, demais 0).
    factors: combinação direta {caso: fator}. Se ambos None, todas as cargas com fator 1.
    """
    if not model.elements:
        raise ModelError("Modelo sem elementos.")
    if case is not None and factors is not None:
        raise ModelError("Informe 'case' ou 'factors', não ambos.")
    if case is not None:
        if case not in model.cases:
            raise ModelError(f"Caso '{case}' inexistente. Casos: {model.cases}")
        factors = {case: 1.0}
    label = case or ("+".join(f"{v:g}·{k}" for k, v in factors.items()) if factors else "TODAS")

    notes: list[str] = []
    node_ids = list(model.nodes)
    dof_index = {nid: (3 * i, 3 * i + 1, 3 * i + 2) for i, nid in enumerate(node_ids)}
    ndof = 3 * len(node_ids)

    # conectividade: nós ligados apenas a treliças têm rotação restringida automaticamente
    connected: dict[str, set] = {nid: set() for nid in node_ids}
    for e in model.elements.values():
        connected[e.ni].add(e.kind)
        connected[e.nj].add(e.kind)
    for nid, kinds in connected.items():
        if not kinds:
            raise ModelError(f"Nó '{nid}' não está ligado a nenhum elemento.")

    K = np.zeros((ndof, ndof))
    F = np.zeros(ndof)
    restrained = np.zeros(ndof, bool)
    d = np.zeros(ndof)
    springs = np.zeros(ndof)

    for nid, n in model.nodes.items():
        idx = dof_index[nid]
        for j in range(3):
            restrained[idx[j]] = n.restraints[j]
            d[idx[j]] = n.prescribed[j]
            springs[idx[j]] = n.springs[j]
        if connected[nid] == {"truss"} and not n.restraints[2]:
            restrained[idx[2]] = True
            notes.append(f"Nó {nid}: rotação restringida automaticamente (só barras de treliça).")

    qloc, load_res = _local_loads(model, factors)

    cache = {}
    for e in model.elements.values():
        L, c, s = model.geometry(e)
        T = T_matrix(c, s)
        kl = k_local(e.kind, e.material.E, e.section.A, e.section.I, L)
        fe = equivalent_nodal_loads(e.kind, *qloc[e.id], L)
        dofs = [*dof_index[e.ni], *dof_index[e.nj]]
        K[np.ix_(dofs, dofs)] += T.T @ kl @ T
        F[dofs] += T.T @ fe
        cache[e.id] = (L, c, s, T, kl, fe, dofs)

    for ld in model.nodal_loads:
        f = 1.0 if factors is None else factors.get(ld.case, 0.0)
        if f == 0.0:
            continue
        idx = dof_index[ld.node]
        F[list(idx)] += f * np.array([ld.Fx, ld.Fy, ld.Mz])
        n = model.nodes[ld.node]
        load_res += f * np.array([ld.Fx, ld.Fy, n.x * ld.Fy - n.y * ld.Fx + ld.Mz])

    K[np.diag_indices(ndof)] += springs

    free = ~restrained
    cond = float("nan")
    if free.any():
        Kff = K[np.ix_(free, free)]
        cond = float(np.linalg.cond(Kff))
        if not np.isfinite(cond) or cond > cond_limit:
            w, vecs = np.linalg.eigh(Kff)
            vec = vecs[:, 0]
            free_ids = np.flatnonzero(free)
            top = free_ids[np.argsort(-np.abs(vec))[:4]]
            names = []
            for g in top:
                nid = node_ids[g // 3]
                names.append(f"{nid}.{('ux', 'uy', 'rz')[g % 3]}")
            raise MechanismError(
                f"Matriz de rigidez singular/mal condicionada (cond={cond:.2e}). "
                f"Provável mecanismo envolvendo: {', '.join(names)}. Revise apoios e vinculações.")
        rhs = F[free] - K[np.ix_(free, restrained)] @ d[restrained]
        d[free] = np.linalg.solve(Kff, rhs)

    R = np.zeros(ndof)
    full = K @ d - F
    R[restrained] = full[restrained]
    spring_forces = -springs * d
    # as molas estão em K: a reação "de apoio" em GL restrito já inclui a mola ali presente
    spring_forces[restrained] = 0.0

    elements = {}
    for e in model.elements.values():
        L, c, s, T, kl, fe, dofs = cache[e.id]
        dl = T @ d[dofs]
        fl = kl @ dl - fe
        elements[e.id] = ElementResult(e.id, e.kind, L, c, s, e.material.E, e.section.A, e.section.I,
                                       qloc[e.id][0], qloc[e.id][1], dl, fl)

    return Result(model, label, dof_index, K, F, d, restrained, R, spring_forces, elements,
                  load_res, notes, cond)


def solve_cases(model: Model) -> dict[str, Result]:
    return {c: solve(model, case=c) for c in model.cases}


def combine(results: dict[str, Result], factors: dict[str, float], name: str | None = None) -> Result:
    """Superposição linear de casos já resolvidos (válida só em análise linear)."""
    keys = [k for k in factors if factors[k] != 0.0]
    model = next(iter(results.values())).model
    if any(any(v != 0.0 for v in n.prescribed) for n in model.nodes.values()):
        raise ModelError("Modelo com recalques prescritos: o recalque entra em todos os casos e seria "
                         "multiplicado pelos fatores. Use solve(model, factors=...) diretamente.")
    if not keys:
        raise ModelError("Combinação vazia.")
    base = results[keys[0]]
    out = copy.copy(base)
    out.case = name or " + ".join(f"{factors[k]:g}·{k}" for k in keys)
    out.F = sum(factors[k] * results[k].F for k in keys)
    out.d = sum(factors[k] * results[k].d for k in keys)
    out.R = sum(factors[k] * results[k].R for k in keys)
    out.spring_forces = sum(factors[k] * results[k].spring_forces for k in keys)
    out.load_resultants = sum(factors[k] * results[k].load_resultants for k in keys)
    out.notes = list(base.notes)
    out.elements = {}
    for eid, er in base.elements.items():
        ne = copy.copy(er)
        ne.qx = sum(factors[k] * results[k].elements[eid].qx for k in keys)
        ne.qy = sum(factors[k] * results[k].elements[eid].qy for k in keys)
        ne.d_local = sum(factors[k] * results[k].elements[eid].d_local for k in keys)
        ne.f_local = sum(factors[k] * results[k].elements[eid].f_local for k in keys)
        out.elements[eid] = ne
    return out
