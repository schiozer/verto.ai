"""Lajes maciças — armadura de flexão por metro (a partir de mx/my ou Wood-Armer) e punção (19.5). NBR 6118:2023.

Unidades: kN, m; momentos por metro [kN·m/m]; armaduras em cm²/m.
"""
from __future__ import annotations

import math

from .beam import as_min_flexao, flexao_retangular
from .materials import BITOLAS, Concrete, Step, Steel, bar_area


def armadura_laje(m_d: float, h: float, d: float, c: Concrete, s: Steel, tipo: str = "negativa") -> dict:
    """As [cm²/m] para momento de cálculo por metro m_d (valor absoluto).

    tipo (tabela 19.1): 'negativa', 'positiva_bidirecional' (≥ 0,67 ρmín), 'positiva_principal' (≥ ρmín),
    'secundaria' (≥ 20 % da principal, 0,9 cm²/m e 0,5 ρmín — aplicar externamente a regra dos 20 %).
    """
    r = flexao_retangular(abs(m_d), 1.0, h, d, c, s) if abs(m_d) > 0 else None
    As_min_viga, _ = as_min_flexao(c, s, 1.0, h)
    rho_min = As_min_viga / h
    fator = {"negativa": 1.0, "positiva_principal": 1.0, "positiva_bidirecional": 0.67, "secundaria": 0.5}[tipo]
    As_min = fator * rho_min * h
    if tipo == "secundaria":
        As_min = max(As_min, 0.9e-4)
    As = max(r["As_calc"] if r else 0.0, As_min)
    smax = min(2 * h, 0.20)
    arranjos = []
    for phi in (6.3, 8.0, 10.0, 12.5, 16.0):
        sp = math.floor(bar_area(phi) / As * 100) / 100
        if 0.08 <= sp:
            arranjos.append((phi, min(sp, smax)))
    passos = (r["passos"][-6:] if r else []) + [
        Step(f"ρmín laje ({tipo})", f"{fator:g}·ρmín (tab. 19.1)", fator * rho_min * 100, "%", "19.3.3.2 / tab. 19.1"),
        Step("As adotada", "máx(As; As,mín)", As * 1e4, "cm²/m", ""),
        Step("s máx", "2h ≤ 20 cm", smax * 100, "cm", "20.1")]
    sug = next((f"φ{p:g} c/{sp*100:.0f}" for p, sp in arranjos), "rever espessura")
    return {"As_cm2_m": As * 1e4, "As_min_cm2_m": As_min * 1e4, "x_d": r["x_d"] if r else 0.0,
            "ok": (r["As2"] == 0 if r else True), "sugestao": sug, "passos": passos}


_K_TAB = ((0.5, 0.45), (1.0, 0.60), (2.0, 0.70), (3.0, 0.80))


def coef_K(c1: float, c2: float) -> float:
    """K da tabela 19.2 (c1 paralelo à excentricidade), interpolado."""
    r = c1 / c2
    if r <= _K_TAB[0][0]:
        return _K_TAB[0][1]
    for (r0, k0), (r1, k1) in zip(_K_TAB[:-1], _K_TAB[1:]):
        if r <= r1:
            return k0 + (k1 - k0) * (r - r0) / (r1 - r0)
    return _K_TAB[-1][1]


def puncao_pilar_interno(Fsd: float, c1: float, c2: float, d: float, rho_x: float, rho_y: float,
                         c: Concrete, Msd1: float = 0.0, Msd2: float = 0.0, sigma_cp: float = 0.0) -> dict:
    """Punção em pilar INTERNO retangular c1 × c2 sem armadura de punção (19.5.2.1, 19.5.2.2, 19.5.3.1-2).

    Fsd: reação de cálculo [kN] (descontada a carga dentro do contorno, se desejado); Msd1 no plano de c1;
    d = altura útil média; ρ = taxas de armadura de flexão tracionada nas duas direções (na faixa 3d além das faces).
    Pilares de BORDA e CANTO: redação reorganizada na Emenda 1:2026 (19.5.2.3) — não implementados aqui.
    """
    av = 1 - c.fck / 250
    u0 = 2 * (c1 + c2)
    tau0 = Fsd / (u0 * d)
    tRd2 = 0.27 * av * c.fcd
    u1 = 2 * (c1 + c2) + 4 * math.pi * d
    Wp1 = c1**2 / 2 + c1 * c2 + 4 * c2 * d + 16 * d**2 + 2 * math.pi * d * c1
    Wp2 = c2**2 / 2 + c2 * c1 + 4 * c1 * d + 16 * d**2 + 2 * math.pi * d * c2
    K1, K2 = coef_K(c1, c2), coef_K(c2, c1)
    tau1 = Fsd / (u1 * d) + K1 * abs(Msd1) / (Wp1 * d) + K2 * abs(Msd2) / (Wp2 * d)
    rho = math.sqrt(rho_x * rho_y)
    d_cm = d * 100
    tRd1 = (0.13 * (1 + math.sqrt(20 / d_cm)) * (100 * rho * c.fck) ** (1 / 3) + 0.10 * sigma_cp / 1e3) * 1e3
    passos = [Step("u0 (contorno C)", "2(c1 + c2)", u0, "m", "19.5.2.1"),
              Step("τSd em C", "Fsd/(u0·d)", tau0 / 1e3, "MPa", "19.5.3.1"),
              Step("τRd2", "0,27·αv·fcd", tRd2 / 1e3, "MPa", "19.5.3.1"),
              Step("u1 (contorno C', 2d)", "2(c1+c2) + 4πd", u1, "m", "19.5.2.1"),
              Step("Wp1", "c1²/2 + c1c2 + 4c2d + 16d² + 2πdc1", Wp1, "m²", "19.5.2.2"),
              Step("K1, K2", "tabela 19.2", K1, f"/ {K2:.2f}", "19.5.2.2"),
              Step("τSd em C'", "Fsd/(u·d) + ΣK·Msd/(Wp·d)", tau1 / 1e3, "MPa", "19.5.2.2"),
              Step("ρ", "√(ρx·ρy)", rho * 100, "%", "19.5.3.2"),
              Step("τRd1", "0,13(1+√(20/d))(100ρfck)^(1/3) + 0,10σcp", tRd1 / 1e3, "MPa", "19.5.3.2")]
    ok_C, ok_C1 = tau0 <= tRd2, tau1 <= tRd1
    return {"ok": ok_C and ok_C1, "ok_C": ok_C, "ok_C1": ok_C1, "tau_Sd_C_MPa": tau0 / 1e3,
            "tau_Rd2_MPa": tRd2 / 1e3, "tau_Sd_C1_MPa": tau1 / 1e3, "tau_Rd1_MPa": tRd1 / 1e3,
            "utilizacao": max(tau0 / tRd2, tau1 / tRd1),
            "observacao": "" if ok_C1 else "τSd > τRd1 em C': prever armadura de punção (19.5.3.3) ou aumentar d/capitel.",
            "passos": passos}
