"""Verificações automáticas de consistência (Skill 06 — auditoria computacional).

Toda análise deve passar por check_all() antes de qualquer resultado ser usado.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .solver import Result


@dataclass
class Check:
    name: str
    value: float
    tol: float
    description: str

    @property
    def ok(self) -> bool:
        return bool(np.isfinite(self.value) and self.value <= self.tol)

    def __str__(self) -> str:
        return f"[{'OK ' if self.ok else 'FALHA'}] {self.name}: {self.value:.2e} (tol {self.tol:.0e}) — {self.description}"


def _scale(res: Result) -> float:
    return max(float(np.abs(res.F).max(initial=0.0)), float(np.abs(res.R).max(initial=0.0)), 1e-12)


def check_symmetry(res: Result, tol=1e-10) -> Check:
    K = res.K
    v = float(np.abs(K - K.T).max() / max(np.abs(K).max(), 1e-30))
    return Check("Simetria de K", v, tol, "max|K−Kᵀ| / max|K| (teorema de Maxwell-Betti)")


def check_residual(res: Result, tol=1e-8) -> Check:
    free = ~res.restrained
    r = (res.K @ res.d - res.F)[free]
    v = float(np.abs(r).max(initial=0.0) / _scale(res))
    return Check("Resíduo K·d − F (GL livres)", v, tol, "equilíbrio nodal do sistema resolvido")


def check_global_equilibrium(res: Result, tol=1e-8) -> Check:
    """1ª ordem: geometria indeformada. 2ª ordem: momento na geometria deformada (forças exatas)."""
    m = res.model
    reac = np.zeros(3)
    absr = 0.0
    for nid, (ix, iy, iz) in res.dof_index.items():
        n = m.nodes[nid]
        rx = res.R[ix] + res.spring_forces[ix]
        ry = res.R[iy] + res.spring_forces[iy]
        rz = res.R[iz] + res.spring_forces[iz]
        reac += [rx, ry, n.x * ry - n.y * rx + rz]
        absr = max(absr, abs(rx), abs(ry))
    tot = res.load_resultants + reac
    if res.second_order:
        # Identidade exata da formulação P-Δ: o desequilíbrio de momento na geometria indeformada
        # é igual a Σ N·(v_j − v_i) das barras (momento das normais com o deslocamento relativo).
        tot[2] -= sum(er.N_geo * (er.d_local[4] - er.d_local[1]) for er in res.elements.values())
    L = max((m.length(e) for e in m.elements.values()), default=1.0)
    ref = max(np.abs(res.load_resultants[:2]).max(), absr, 1e-12)
    v = float(max(abs(tot[0]), abs(tot[1]), abs(tot[2]) / L) / ref)
    desc = "cargas aplicadas + reações + molas = 0 (corpo livre da estrutura inteira)"
    if res.second_order:
        desc += "; ΣM inclui Σ N·Δv das barras (P-Δ)"
    return Check("Equilíbrio global (ΣFx, ΣFy, ΣM)", v, tol, desc)


def check_element_equilibrium(res: Result, tol=1e-8) -> Check:
    worst = 0.0
    for er in res.elements.values():
        f, L = er.f_local, er.L
        Fx, Fy, Mi = er.loads.totals()
        e1 = f[0] + f[3] + Fx
        e2 = f[1] + f[4] + Fy
        e3 = f[2] + f[5] + f[4] * L + Mi - er.N_geo * (er.d_local[4] - er.d_local[1])
        ref = max(np.abs(f).max(), abs(Fx), abs(Fy), abs(Mi) / L, 1e-12)
        worst = max(worst, abs(e1) / ref, abs(e2) / ref, abs(e3) / (ref * L))
    return Check("Equilíbrio de cada barra", worst, tol, "esforços de extremidade + cargas na barra = 0")


def check_energy(res: Result, tol=1e-8) -> Check:
    U = 0.5 * res.d @ res.K @ res.d
    W = 0.5 * res.d @ (res.F + res.R)
    v = float(abs(U - W) / max(abs(U), abs(W), 1e-30))
    return Check("Energia (U = W)", v, tol, "½dᵀKd = ½dᵀ(F+R) — trabalho externo = energia de deformação")


def check_continuity(res: Result, tol=1e-8) -> Check:
    """Compatibilidade: extremidades da barra x nós (translações e, sem rótula, rotações).

    As rotações vêm da integração exata de M/EI ao longo da barra; batem com as rotações nodais
    somente se as cargas nodais equivalentes estiverem corretas — é uma verificação independente.
    Não se aplica a barras em 2ª ordem (a linha elástica integrada é de 1ª ordem).
    """
    worst = 0.0
    m = res.model
    dscale = max([np.abs(res.d).max(initial=0.0), 1e-15]
                 + [abs(float(er.v(er.L / 2))) for er in res.elements.values()])
    for e in m.elements.values():
        er = res.elements[e.id]
        c, s = er.c, er.s
        for k, nid in ((0, e.ni), (3, e.nj)):
            ux, uy, _ = res.displacement(nid)
            worst = max(worst, abs(c * ux + s * uy - er.d_local[k]) / dscale,
                        abs(-s * ux + c * uy - er.d_local[k + 1]) / dscale)
        worst = max(worst, abs(er.u(er.L) - er.d_local[3]) / dscale)
        if e.kind == "frame" and not res.second_order:
            rscale = max(np.abs(res.d[2::3]).max(initial=0.0), dscale / er.L, abs(float(er.theta(er.L / 4))))
            if not e.release_i:
                worst = max(worst, abs(er.theta(0.0) - er.d_local[2]) / rscale)
            if not e.release_j:
                worst = max(worst, abs(er.theta(er.L) - er.d_local[5]) / rscale)
    return Check("Compatibilidade nó–barra", worst, tol,
                 "u(L), v(0), v(L) e rotações das extremidades contínuas coincidem com os nós")


def check_releases(res: Result, tol=1e-9) -> Check:
    worst = 0.0
    for er in res.elements.values():
        ref = max(np.abs(er.f_local).max(), 1e-12)
        if er.release_i:
            worst = max(worst, abs(er.M(0.0)) / ref)
        if er.release_j:
            worst = max(worst, abs(er.M(er.L)) / ref)
    return Check("Rótulas com momento nulo", worst, tol, "M = 0 nas extremidades liberadas")


def check_all(res: Result) -> list[Check]:
    checks = [check_symmetry(res), check_residual(res), check_global_equilibrium(res),
              check_element_equilibrium(res), check_energy(res), check_continuity(res)]
    if any(er.release_i or er.release_j for er in res.elements.values()):
        checks.append(check_releases(res))
    return checks


def assert_all(res: Result) -> list[Check]:
    checks = check_all(res)
    bad = [c for c in checks if not c.ok]
    if bad:
        raise AssertionError("Verificações falharam:\n" + "\n".join(map(str, bad)))
    return checks


def compare(name: str, numeric: float, reference: float, rtol: float = 1e-6, atol: float = 1e-9) -> dict:
    """Comparação numérico x referência com erro relativo (benchmarking)."""
    err = abs(numeric - reference) / max(abs(reference), atol)
    return {"grandeza": name, "numérico": numeric, "referência": reference,
            "erro_rel": err, "ok": err <= rtol or abs(numeric - reference) <= atol}
