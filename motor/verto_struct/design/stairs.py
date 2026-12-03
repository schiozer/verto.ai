"""Escadas de concreto armado — laje armada longitudinalmente (lance reto com patamares), NBR 6118:2023.

Modelo: viga de 1 m de largura em projeção horizontal, biapoiada nas vigas de extremidade, resolvida pelo motor
(trechos de patamar e de lance com cargas próprias). Cargas por m² de projeção horizontal:
  lance:   25·(h/cos α + e/2) + revestimento + q;   patamar: 25·h + revestimento + q.
q (sobrecarga de escadas) é ENTRADA — conferir na NBR 6120:2019 o valor para o uso (com/sem acesso ao público).
"""
from __future__ import annotations

import math

import numpy as np

from ..model import Material, Model, Section
from ..solver import solve
from .beam import fissuracao, flecha
from .combos import PSI
from .materials import Concrete, Step, Steel, bar_area
from .slab import armadura_laje

GAMMA_C = 25.0


def vrd1_laje(d: float, As: float, c: Concrete, bw: float = 1.0, k_ancorada: bool = True) -> float:
    """Força cortante resistente de laje sem armadura transversal (19.4.1), por bw (kN)."""
    tau_rd = 0.25 * c.fctd
    k = max(1.6 - d, 1.0) if k_ancorada else 1.0
    rho1 = min(As / (bw * d), 0.02)
    return tau_rd * k * (1.2 + 40 * rho1) * bw * d


def escada(espelho: float, piso: float, n_espelhos: int, h: float, c: Concrete, s: Steel,
           patamar_ini: float = 0.0, patamar_fim: float = 0.0, revestimento: float = 1.0, q: float = 2.5,
           uso: str = "residencial", cobrimento: float = 0.025, caa: int = 2) -> dict:
    """Escada armada longitudinalmente, biapoiada (vigas nas extremidades). Medidas em m; cargas em kN/m²."""
    if n_espelhos < 2:
        raise ValueError("Use pelo menos 2 espelhos.")
    Lh = (n_espelhos - 1) * piso
    alpha = math.atan(espelho / piso)
    L = patamar_ini + Lh + patamar_fim
    g_l = GAMMA_C * (h / math.cos(alpha) + espelho / 2) + revestimento
    g_p = GAMMA_C * h + revestimento
    trechos = [(0.0, patamar_ini, g_p), (patamar_ini, patamar_ini + Lh, g_l), (patamar_ini + Lh, L, g_p)]
    trechos = [t for t in trechos if t[1] - t[0] > 1e-9]
    Ecs = c.Ecs_MPa * 1e3
    psi = PSI[uso]

    def analisa(fg, fq, n_div=8):
        m = Model("escada")
        xs = sorted({0.0, L, *[t[0] for t in trechos], *[t[1] for t in trechos]})
        pts = []
        for a, b in zip(xs[:-1], xs[1:]):
            pts += list(np.linspace(a, b, n_div + 1)[:-1])
        pts.append(L)
        for i, x in enumerate(pts):
            m.node(f"N{i}", float(x), 0.0)
        mat, sec = Material("C", Ecs), Section.rectangle(1.0, h)
        for i in range(len(pts) - 1):
            e = f"E{i}"
            m.element(e, f"N{i}", f"N{i+1}", mat, sec)
            xm = (pts[i] + pts[i + 1]) / 2
            g = next(t[2] for t in trechos if t[0] - 1e-9 <= xm <= t[1] + 1e-9)
            m.load_element(e, qy=-(fg * g + fq * q), system="global")
        m.pinned("N0")
        m.roller(f"N{len(pts) - 1}")
        r = solve(m)
        Ms = [max(abs(r.elements[f"E{i}"].M(t)) for t in np.linspace(0, 1, 5) * (pts[i + 1] - pts[i]))
              for i in range(len(pts) - 1)]
        V = max(abs(r.elements["E0"].V(0.0)), abs(r.elements[f"E{len(pts) - 2}"].V(pts[-1] - pts[-2])))
        vmax = max(abs(r.displacement(f"N{i}")[1]) for i in range(len(pts)))
        Ra, Rb = r.reaction("N0")[1], r.reaction(f"N{len(pts) - 1}")[1]
        return max(Ms), V, vmax, Ra, Rb

    Md, Vd, _, _, _ = analisa(1.4, 1.4)
    Mk, _, _, Rka, Rkb = analisa(1.0, 1.0)
    Mfr, _, _, _, _ = analisa(1.0, psi[1])
    Mqp, _, a_el, _, _ = analisa(1.0, psi[2])
    d = h - cobrimento - 0.005
    arm = armadura_laje(Md, h, d, c, s, "positiva_principal")
    As = arm["As_cm2_m"] / 1e4
    sec = armadura_laje(0.0, h, d, c, s, "secundaria")
    As_dist = max(sec["As_cm2_m"] / 1e4, 0.2 * As)
    phi_d = next((p for p in (5.0, 6.3, 8.0) if bar_area(p) / As_dist >= 0.10), 8.0)
    s_d = min(math.floor(bar_area(phi_d) / As_dist * 100) / 100, 0.33)
    phi = float(arm["sugestao"].split()[0][1:]) if arm["sugestao"].startswith("φ") else 10.0
    sp = float(arm["sugestao"].split("c/")[1]) / 100 if "c/" in arm["sugestao"] else 0.15
    As_ef = bar_area(phi) / sp
    vr = vrd1_laje(d, As_ef, c)
    fis = fissuracao(Mfr, 1.0, h, d, As_ef, phi, c, s, caa, cobrimento + 0.005)
    fl = flecha(a_el, Mqp, 1.0, h, d, As_ef, c, s, L)
    blondel = 2 * espelho + piso
    passos = [Step("Inclinação do lance", "atan(e/p)", math.degrees(alpha), "°", ""),
              Step("Projeção do lance", "(n − 1)·p", Lh, "m", ""),
              Step("Vão total (projeção)", "patamares + lance", L, "m", ""),
              Step("Carga permanente no lance", "25·(h/cos α + e/2) + rev.", g_l, "kN/m²", "NBR 6120 (γc = 25 kN/m³)"),
              Step("Carga permanente no patamar", "25·h + rev.", g_p, "kN/m²", ""),
              Step("Sobrecarga q", "entrada", q, "kN/m²", "NBR 6120:2019 — CONFERIR para o uso"),
              Step("Md máx.", "1,4·(g + q) — motor", Md, "kN·m/m", ""),
              Step("Vd no apoio", "1,4·(g + q) — motor", Vd, "kN/m", ""),
              Step("VRd1 (sem estribos)", "τRd·k·(1,2 + 40ρ1)·d", vr, "kN/m", "NBR 6118 19.4.1"),
              Step("Armadura de distribuição", "≥ 20 % As; ≥ 0,9 cm²/m; s ≤ 33 cm", As_dist * 1e4, "cm²/m", "NBR 6118 20.1 — CONFERIR"),
              Step("2e + p (Blondel)", "63 a 64 cm recomendado", blondel * 100, "cm", "prática / código de obras")]
    ok = arm["ok"] and Vd <= vr and fis["ok"] and fl["ok"]
    return {"ok": bool(ok), "alpha": math.degrees(alpha), "L": L, "Lh": Lh, "g_lance": g_l, "g_patamar": g_p,
            "Md": Md, "Vd": Vd, "VRd1": vr, "As": arm["As_cm2_m"], "sugestao": arm["sugestao"],
            "As_dist": As_dist * 1e4, "sug_dist": f"φ{phi_d:g} c/{s_d * 100:.0f}", "wk": fis["wk_mm"], "wk_lim": fis["lim_mm"],
            "flecha": fl, "R_ini": Rka, "R_fim": Rkb, "blondel": blondel, "trechos": trechos,
            "passos": passos + arm["passos"], "passos_fis": fis["passos"], "passos_flecha": fl["passos"]}
