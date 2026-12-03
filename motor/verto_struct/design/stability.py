"""Estabilidade global de edifícios de concreto — parâmetros α e γz (ABNT NBR 6118:2023, 15.5).

Pórtico plano de contraventamento gerado e resolvido pelo motor (rigidez direta, 1ª ordem):
  - γz (15.5.3): ΔMtot,d = Σ Pd·δ (δ com rigidez reduzida, 15.7.3: vigas 0,4·Eci·Ic, pilares 0,8·Eci·Ic);
    M1,tot,d = Σ Hd·z. γz ≤ 1,1 → nós fixos; 1,1 < γz ≤ 1,3 → esforços horizontais × 0,95·γz (CONFERIR 2023);
  - α (15.5.2): pilar equivalente engastado com o mesmo deslocamento de topo (Ecs·Ic, seção bruta),
    α = Htot·√(Nk/(Ecs·Ic)); α1 = 0,2 + 0,1n (n ≤ 3) ou 0,5 / 0,6 / 0,7 (só pórticos / associação / só pilares-parede).
"""
from __future__ import annotations

import math

import numpy as np

from ..model import Material, Model, Section
from ..solver import solve
from .materials import Concrete, Step


def portico_plano(n_pav: int, pe_direito: float, vaos: list, pilar: tuple, viga: tuple, E_pilar: float,
                  E_viga: float, q_vert: float, H_pav: list) -> Model:
    """Pórtico regular: n_pav pavimentos, vãos (m), pilar (b, h_no_plano), viga (bw, h) em m; E em kN/m².

    q_vert: carga vertical distribuída nas vigas (kN/m, sentido −y); H_pav: força horizontal por pavimento (kN).
    """
    m = Model("pórtico de contraventamento")
    xs = np.concatenate([[0.0], np.cumsum(vaos)])
    mp, mv = Material("pilar", E_pilar), Material("viga", E_viga)
    sp, sv = Section.rectangle(*pilar), Section.rectangle(*viga)
    for j in range(n_pav + 1):
        for i, x in enumerate(xs):
            m.node(f"N{j}_{i}", float(x), j * pe_direito)
    for i in range(len(xs)):
        m.fixed(f"N0_{i}")
    for j in range(1, n_pav + 1):
        for i in range(len(xs)):
            m.element(f"P{j}_{i}", f"N{j-1}_{i}", f"N{j}_{i}", mp, sp)
        for i in range(len(vaos)):
            e = f"V{j}_{i}"
            m.element(e, f"N{j}_{i}", f"N{j}_{i+1}", mv, sv)
            if q_vert:
                m.load_element(e, qy=-q_vert, system="global")
        if H_pav[j - 1]:
            m.load_node(f"N{j}_0", Fx=H_pav[j - 1])
    return m


def _deslocs(res, n_pav, n_col):
    return [float(np.mean([res.displacement(f"N{j}_{i}")[0] for i in range(n_col)])) for j in range(1, n_pav + 1)]


def estabilidade_global(n_pav: int, pe_direito: float, vaos: list, pilar: tuple, viga: tuple, c: Concrete,
                        gk: float, qk: float, Hk: list, psi0: float = 0.5, gamma_f: float = 1.4,
                        tipo_contraventamento: str = "porticos") -> dict:
    """γz e α para um pórtico plano de contraventamento.

    gk, qk: cargas verticais características nas vigas (kN/m); Hk: vento característico por pavimento no pórtico (kN).
    Combinação de γz: γf·(G + W + ψ0·Q) — vento como ação variável principal.
    """
    n_col, L = len(vaos) + 1, sum(vaos)
    Htot = n_pav * pe_direito
    Eci, Ecs = c.Eci_MPa * 1e3, c.Ecs_MPa * 1e3
    # --- γz: 1ª ordem com rigidez reduzida (15.7.3)
    qd = gamma_f * (gk + psi0 * qk)
    Hd = [gamma_f * h for h in Hk]
    m = portico_plano(n_pav, pe_direito, vaos, pilar, viga, 0.8 * Eci, 0.4 * Eci, qd, Hd)
    r = solve(m)
    d = _deslocs(r, n_pav, n_col)
    Pd = [qd * L] * n_pav
    dM = sum(P * dl for P, dl in zip(Pd, d))
    M1 = sum(h * (j + 1) * pe_direito for j, h in enumerate(Hd))
    gz = 1.0 / (1.0 - dM / M1) if dM < M1 else math.inf
    # --- α: pilar equivalente (seção bruta, Ecs) com o mesmo deslocamento de topo sob o vento característico
    m2 = portico_plano(n_pav, pe_direito, vaos, pilar, viga, Ecs, Ecs, 0.0, Hk)
    dt = _deslocs(solve(m2), n_pav, n_col)[-1]
    zs = [(j + 1) * pe_direito for j in range(n_pav)]
    EIeq = sum(F * z**2 * (3 * Htot - z) for F, z in zip(Hk, zs)) / (6 * dt)
    Nk = (gk + qk) * L * n_pav
    alpha = Htot * math.sqrt(Nk / EIeq)
    a1 = 0.2 + 0.1 * n_pav if n_pav <= 3 else {"porticos": 0.5, "associacao": 0.6, "pilares-parede": 0.7}[tipo_contraventamento]
    if gz <= 1.1:
        concl = "Nós fixos (γz ≤ 1,1): efeitos globais de 2ª ordem podem ser desprezados."
    elif gz <= 1.3:
        concl = f"Nós móveis: multiplicar esforços horizontais por 0,95·γz = {0.95 * gz:.3f} (CONFERIR 15.7.2)."
    else:
        concl = "γz > 1,3: enrijecer a estrutura ou fazer análise de 2ª ordem (P-Δ) com não linearidade física."
    passos = [Step("Rigidez para γz", "vigas 0,4·Eci·Ic; pilares 0,8·Eci·Ic", Eci / 1e3, "MPa (Eci)", "NBR 6118 15.7.3"),
              Step("Carga vertical de cálculo", "γf·(g + ψ0·q)", qd, "kN/m", f"ψ0 = {psi0:g}"),
              Step("M1,tot,d", "Σ Hd·z", M1, "kN·m", "15.5.3"),
              Step("ΔMtot,d", "Σ Pd·δ (1ª ordem)", dM, "kN·m", "15.5.3"),
              Step("γz", "1/(1 − ΔMtot,d/M1,tot,d)", gz, "", "15.5.3"),
              Step("Deslocamento de topo (Ecs·Ic, vento k)", "análise do pórtico", dt * 1e3, "mm", ""),
              Step("Ecs·Ic equivalente", "Σ F·z²(3H − z)/(6·δtopo)", EIeq, "kN·m²", "15.5.2"),
              Step("Nk", "Σ (g + q)·L por pavimento", Nk, "kN", ""),
              Step("α", "Htot·√(Nk/(Ecs·Ic))", alpha, f"(α1 = {a1:g})", "15.5.2 — α1 CONFERIR")]
    return {"gamma_z": gz, "alpha": alpha, "alpha1": a1, "nos_fixos_gz": gz <= 1.1, "nos_fixos_alpha": alpha <= a1,
            "ok": gz <= 1.3, "conclusao": concl, "deslocamentos_d": d, "desloc_topo_k": dt, "M1": M1, "dM": dM,
            "EI_eq": EIeq, "Nk": Nk, "deriva_k": dt / Htot, "passos": passos}
