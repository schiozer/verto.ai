"""Elementos especiais por bielas e tirantes (ABNT NBR 6118:2023, seção 22): consolo curto, dente Gerber e
viga-parede biapoiada.

Limites de tensão (22.3 — CONFERIR numeração e valores na edição 2023), αv2 = 1 − fck/250:
  fcd1 = 0,85·αv2·fcd  (bielas prismáticas; nós CCC)
  fcd2 = 0,60·αv2·fcd  (bielas atravessadas por mais de um tirante; nós CTT/TTT)
  fcd3 = 0,72·αv2·fcd  (bielas atravessadas por um tirante; nós CCT)
Inclinação das bielas: 0,57 ≤ tan θ ≤ 2 (≈ 29,7° a 63,4°).
Consolo e dente: modelo de uma biela e um tirante; nó inferior CCC hidrostático (σ = fcd1) define a profundidade
do banzo comprimido e o braço z (iterativo). Armadura de costura ≥ 40 % do tirante (NBR 9062:2017).
Viga-parede: braço z e altura da faixa do tirante por Leonhardt & Mönnig (CEB-FIP 1978); opção de conferir z
por elementos finitos de chapa (QM6) do motor.
"""
from __future__ import annotations

import math

from .materials import Concrete, Step, Steel, bar_area, choose_bars


def limites_bielas(c: Concrete) -> dict:
    av2 = 1 - c.fck / 250
    return {"av2": av2, "fcd1": 0.85 * av2 * c.fcd, "fcd2": 0.60 * av2 * c.fcd, "fcd3": 0.72 * av2 * c.fcd}


def _barras(As, phis=(8.0, 10.0, 12.5, 16.0, 20.0, 25.0)):
    """Prefere 4 a 8 barras (cabem e ancoram melhor em consolos e tirantes); senão, o menor excesso."""
    op = choose_bars(As, phis=phis)
    boas = [o for o in op if 4 <= o[0] <= 8]
    o = (sorted(boas, key=lambda t: t[2]) or op or [None])[0]
    return f"{o[0]} φ{o[1]:g}" if o else "rever"


def consolo(Fd: float, a: float, b: float, h: float, d: float, c: Concrete, s: Steel, Hd: float | None = None,
            c_apoio: float = 0.15, larg_pilar: float = 0.40) -> dict:
    """Consolo curto por bielas e tirantes. Fd (kN, cálculo) a uma distância a (m) da face do pilar; b: largura;
    h, d: altura total e útil na face do pilar; c_apoio: comprimento da placa de apoio (na direção de a);
    Hd: força horizontal de cálculo (padrão 0,2·Fd — CONFERIR com NBR 9062 conforme o tipo de apoio)."""
    Hd = 0.2 * Fd if Hd is None else Hd
    L = limites_bielas(c)
    u = 2 * (h - d)                                  # altura do nó superior (envolve o tirante)
    y = 0.1 * d
    for _ in range(100):
        z = d - y / 2
        T = (Fd * a + Hd * (z + (h - d))) / z
        y_new = (T - Hd) / (b * L["fcd1"])           # banzo comprimido equilibra a parcela de flexão
        if abs(y_new - y) < 1e-9:
            break
        y = y_new
    z = d - y / 2
    th = math.atan(z / a) if a > 0 else math.pi / 2
    C = Fd / math.sin(th)
    s_apoio = Fd / (b * c_apoio)
    w_sup = c_apoio * math.sin(th) + u * math.cos(th)
    s_sup = C / (b * w_sup)
    l_h = Fd / (b * L["fcd1"])                       # largura do nó inferior na face do pilar (nó hidrostático)
    As = T / s.fyd
    As_cost = 0.4 * As
    ad = a / d
    tipo = "muito curto" if ad < 0.5 else "curto" if ad <= 1.0 else "longo (dimensionar como viga)"
    okth = 0.57 <= math.tan(th) <= 2.0
    ok = (s_apoio <= L["fcd3"] and s_sup <= L["fcd3"] and okth and y + l_h * 0 <= 0.5 * d and l_h <= larg_pilar
          and tipo == "curto")
    passos = [Step("a/d", "classificação", ad, f"→ consolo {tipo}", "NBR 6118 22.5 / NBR 9062"),
              Step("fcd1 / fcd2 / fcd3", "0,85 / 0,60 / 0,72 · αv2 · fcd", L["fcd1"] / 1e3,
                   f"/ {L['fcd2'] / 1e3:.1f} / {L['fcd3'] / 1e3:.1f} MPa", "NBR 6118 22.3 — CONFERIR"),
              Step("Hd", "entrada (padrão 0,2·Fd)", Hd, "kN", "NBR 9062 — CONFERIR"),
              Step("Braço z", "d − y/2 (nó inferior CCC com fcd1)", z, "m", ""),
              Step("θ da biela", "atan(z/a); 0,57 ≤ tan θ ≤ 2", math.degrees(th), "°", "22.3"),
              Step("Força no tirante", "(Fd·a + Hd·(z + h − d))/z", T, "kN", ""),
              Step("As do tirante", "T/fyd", As * 1e4, f"cm² → {_barras(As)}", ""),
              Step("Armadura de costura", "≥ 40 % do tirante, em 2/3 de d", As_cost * 1e4,
                   f"cm² → {_barras(As_cost, (6.3, 8.0, 10.0))} (estribos horizontais, s ≤ 10 cm e ≤ a)", "NBR 9062"),
              Step("σ sob a placa de apoio (nó CCT)", "Fd/(b·c)", s_apoio / 1e3, f"MPa (≤ fcd3 = {L['fcd3'] / 1e3:.1f})", "22.3"),
              Step("σ na biela junto ao apoio", "C/(b·(c·sen θ + u·cos θ))", s_sup / 1e3, f"MPa (≤ fcd3)", "22.3"),
              Step("Nó inferior: largura na face do pilar", "Fd/(b·fcd1)", l_h, f"m (pilar {larg_pilar:.2f} m)", "")]
    return {"ok": bool(ok), "tipo": tipo, "a_d": ad, "z": z, "theta": math.degrees(th), "T": T, "As": As * 1e4,
            "barras": _barras(As), "As_cost": As_cost * 1e4, "costura": _barras(As_cost, (6.3, 8.0, 10.0)),
            "s_apoio": s_apoio / 1e3, "s_biela": s_sup / 1e3, "fcd3": L["fcd3"] / 1e3, "Hd": Hd, "passos": passos}


def dente_gerber(Fd: float, a: float, b: float, h_dente: float, d_dente: float, c: Concrete, s: Steel,
                 Hd: float | None = None, c_apoio: float = 0.15) -> dict:
    """Dente Gerber: o dente funciona como consolo invertido (tirante horizontal no dente) e a reação sobe para a
    viga pela armadura de suspensão junto ao canto reentrante, dimensionada para Fd (22.5 — CONFERIR)."""
    r = consolo(Fd, a, b, h_dente, d_dente, c, s, Hd, c_apoio, larg_pilar=10.0)
    As_s = Fd / s.fyd
    estr = None
    for phi in (8.0, 10.0, 12.5):
        n = math.ceil(As_s / (2 * bar_area(phi)))
        if n <= 6:
            estr = f"{n} estribos φ{phi:g} (2 ramos)"
            break
    passos = r["passos"] + [Step("Armadura de suspensão", "Fd/fyd, junto ao canto, em ≈ h_dente/2", As_s * 1e4,
                                 f"cm² → {estr or 'rever'}", "NBR 6118 22.5 — CONFERIR")]
    return {**r, "As_susp": As_s * 1e4, "suspensao": estr or "rever", "passos": passos}


def viga_parede(p: float, l: float, h: float, b: float, c: Concrete, s: Steel, c_apoio: float = 0.30,
                carga_inferior: float = 0.0, mef: bool = False) -> dict:
    """Viga-parede biapoiada com carga uniforme de cálculo p (kN/m, no topo) e carga_inferior (kN/m, pendurada na base).

    z e faixa do tirante (Leonhardt & Mönnig): 1 ≤ l/h ≤ 2 → z = 0,2(l + 2h), faixa = 0,25h − 0,05l;
    l/h < 1 → z = 0,6·l, faixa = 0,15·l. Classificação NBR 6118: biapoiada com l/h < 2.
    """
    lh = l / h
    if lh >= 2:
        tipo = "viga comum (l/h ≥ 2): dimensionar como viga"
    else:
        tipo = "viga-parede"
    z = 0.2 * (l + 2 * h) if lh >= 1 else 0.6 * l
    faixa = (0.25 * h - 0.05 * l) if lh >= 1 else 0.15 * l
    ptot = p + carga_inferior
    M = ptot * l**2 / 8
    T = M / z
    As = T / s.fyd
    R = ptot * l / 2
    L = limites_bielas(c)
    s_apoio = R / (b * c_apoio)
    th = math.atan(z / (l / 4))
    C = R / math.sin(th)
    w = c_apoio * math.sin(th) + faixa * math.cos(th)
    s_biela = C / (b * w)
    As_susp = carga_inferior / s.fyd                 # por metro
    ro_malha = 0.00075                               # por face, cada direção — CONFERIR 22.4
    As_malha = ro_malha * b
    phi_m = next((ph for ph in (6.3, 8.0, 10.0) if bar_area(ph) / As_malha >= 0.10), 10.0)
    s_m = min(math.floor(bar_area(phi_m) / As_malha * 100) / 100, 0.20, 2 * b)
    zf = None
    if mef:
        zf = z_mef_viga_parede(l, h, b, c.Ecs_MPa * 1e3, ptot, c_apoio)
    passos = [Step("l/h", "biapoiada: viga-parede se l/h < 2", lh, f"→ {tipo}", "NBR 6118 22.4 — CONFERIR"),
              Step("M (vão)", "p·l²/8", M, "kN·m", ""),
              Step("Braço z", "0,2(l + 2h) ou 0,6l", z, "m", "Leonhardt & Mönnig / CEB-FIP 1978")]
    if zf:
        passos.append(Step("Braço z por MEF (chapa, elástico)", "M/T da seção central", zf, "m", "conferência"))
    passos += [Step("Força no tirante", "M/z", T, "kN", ""),
               Step("As do tirante (faixa inferior)", f"T/fyd, distribuída em {faixa * 100:.0f} cm", As * 1e4,
                    f"cm² → {_barras(As)}", "ancorar inteira além dos apoios"),
               Step("σ sobre o apoio (nó CCT)", "R/(b·c)", s_apoio / 1e3, f"MPa (≤ fcd3 = {L['fcd3'] / 1e3:.1f})", "22.3"),
               Step("σ na biela junto ao apoio", "C/(b·(c·sen θ + faixa·cos θ))", s_biela / 1e3, "MPa (≤ fcd3)", "22.3"),
               Step("Malha de alma (cada face, cada direção)", "0,075 %·b", As_malha * 1e4,
                    f"cm²/m → φ{phi_m:g} c/{s_m * 100:.0f}", "22.4 — CONFERIR")]
    if carga_inferior:
        passos.append(Step("Armadura de suspensão (carga na base)", "p_inf/fyd", As_susp * 1e4, "cm²/m", "22.4"))
    ok = lh < 2 and s_apoio <= L["fcd3"] and s_biela <= L["fcd3"]
    return {"ok": bool(ok), "tipo": tipo, "l_h": lh, "z": z, "z_mef": zf, "faixa": faixa, "M": M, "T": T,
            "As": As * 1e4, "barras": _barras(As), "R": R, "s_apoio": s_apoio / 1e3, "s_biela": s_biela / 1e3,
            "fcd3": L["fcd3"] / 1e3, "malha": f"φ{phi_m:g} c/{s_m * 100:.0f}", "As_susp": As_susp * 1e4,
            "theta": math.degrees(th), "passos": passos}


def z_mef_viga_parede(l, h, b, E, p, c_apoio=0.30, n=40):
    n = n + n % 2
    """Braço de alavanca elástico na seção central por chapa QM6: z = M / T, T = ∫ σx⁺ dA."""
    import numpy as np

    from ..fem.membrane import MembraneModel
    from ..fem.mesh import rectangle

    ny = max(8, round(n * h / l))
    mesh = rectangle(l, h, n, ny)
    m = MembraneModel(mesh, E, 0.2, b)
    X, Y = mesh.nodes.T
    base = np.flatnonzero(np.isclose(Y, 0.0))
    esq = base[X[base] <= c_apoio / 2 + 1e-9]
    dir_ = base[X[base] >= l - c_apoio / 2 - 1e-9]
    m.fix(esq, ux=True, uy=True)
    m.fix(dir_, ux=False, uy=True)
    m.edge_load(np.flatnonzero(np.isclose(Y, h)), ty=-p)
    r = m.solve()
    nd = r.nodal()
    col = np.flatnonzero(np.isclose(X, l / 2))           # n par: há uma coluna de nós no meio do vão
    order = np.argsort(Y[col])
    ys, sx = Y[col][order], nd["sx"][col][order]
    yf = np.linspace(0, h, 2001)
    sxf = np.interp(yf, ys, sx)
    dy = np.diff(yf)
    T = float(np.sum((np.maximum(sxf[1:], 0) + np.maximum(sxf[:-1], 0)) * dy) / 2) * b
    M = p * l**2 / 8
    return M / T
