"""Pilares de concreto armado — esbeltez, momento mínimo, 2ª ordem local e dimensionamento (NBR 6118:2023).

Métodos de 2ª ordem local (15.8.3.3), para λ ≤ 90 e seção/armadura constantes:
  - pilar-padrão com curvatura aproximada (15.8.3.3.2);
  - pilar-padrão com rigidez κ aproximada (15.8.3.3.3).
Para 90 < λ ≤ 140 a norma exige pilar-padrão acoplado a diagramas M, N, 1/r (15.8.3.3.4) e,
acima de 140, método geral — fora do escopo desta função (retorna erro explícito).
Unidades: kN, m. Nd > 0 compressão.
"""
from __future__ import annotations

import math

from .materials import Concrete, Step, Steel
from .section import RCSection, design_scale


def alpha_b(MA: float, MB: float, tipo: str = "biapoiado", cargas_transversais: bool = False,
            abaixo_do_minimo: bool = False) -> float:
    """αb (15.8.2). MA ≥ |MB| em valor absoluto; MB com sinal negativo se tracionar o lado oposto (curvatura dupla)."""
    if cargas_transversais or abaixo_do_minimo:
        return 1.0
    if tipo == "balanco":
        return max(0.80 + 0.20 * MB / MA, 0.85) if MA else 1.0
    return min(max(0.60 + 0.40 * MB / MA, 0.40), 1.0) if MA else 1.0


def lambda_1(e1_h: float, ab: float) -> float:
    """λ1 = (25 + 12,5·e1/h)/αb, com 35 ≤ λ1 ≤ 90 (15.8.2)."""
    return min(max((25 + 12.5 * e1_h) / ab, 35.0), 90.0)


def segunda_ordem_direcao(Nd: float, M1d_A: float, M1d_B: float, h: float, le: float, Ac: float,
                          c: Concrete, tipo: str = "biapoiado", cargas_transversais: bool = False,
                          metodo: str = "curvatura") -> dict:
    """Momento total de cálculo numa direção (h = dimensão da seção nessa direção)."""
    passos = []
    i = h / math.sqrt(12)
    lam = le / i
    M1min = Nd * (0.015 + 0.03 * h)
    passos += [Step("λ", "le/i, i = h/√12", lam, "", "15.8.2"),
               Step("M1d,mín", "Nd·(0,015 + 0,03·h)", M1min, "kN·m", "11.3.3.4.3")]
    MA = max(abs(M1d_A), abs(M1d_B))
    MB = M1d_B if abs(M1d_A) >= abs(M1d_B) else M1d_A
    if abs(M1d_A) < abs(M1d_B):
        MB = M1d_A
    sinal = 1.0 if (M1d_A * M1d_B) >= 0 else -1.0
    abaixo = MA < M1min
    ab = alpha_b(MA, sinal * min(abs(M1d_A), abs(M1d_B)), tipo, cargas_transversais, abaixo)
    MAd = max(MA, M1min)
    e1 = MAd / Nd
    l1 = lambda_1(e1 / h, ab)
    passos += [Step("αb", "15.8.2", ab, "", "15.8.2"), Step("λ1", "(25 + 12,5·e1/h)/αb", l1, "", "15.8.2")]
    if lam > 140:
        raise ValueError("λ > 140: exige método geral (15.8.3.2) — fora do escopo desta rotina.")
    if lam > 90:
        raise ValueError("90 < λ ≤ 140: usar pilar-padrão acoplado a diagramas M, N, 1/r (15.8.3.3.4).")
    nu = Nd / (Ac * c.fcd)
    if lam <= l1:
        Md = MAd
        passos.append(Step("Efeitos de 2ª ordem locais", "λ ≤ λ1 → dispensados", 0.0, "", "15.8.2"))
    elif metodo == "curvatura":
        r_inv = min(0.005 / (h * (nu + 0.5)), 0.005 / h)
        M2 = Nd * le**2 / 10 * r_inv
        Md = max(ab * MAd + M2, MAd)
        passos += [Step("ν", "Nd/(Ac·fcd)", nu, "", ""),
                   Step("1/r", "0,005/[h(ν+0,5)] ≤ 0,005/h", r_inv, "1/m", "15.8.3.3.2"),
                   Step("Md,tot", "αb·M1d,A + Nd·le²/10·1/r ≥ M1d,A", Md, "kN·m", "15.8.3.3.2")]
    else:
        # κ = 32(1 + 5·Md/(h·Nd))·ν ;  Md = αb·M1/(1 − λ²/(120κ/ν))  → equação do 2º grau em Md
        a = 5 * h
        b = h**2 * Nd - Nd * le**2 / 320 - 5 * h * ab * MAd
        cc = -Nd * h**2 * ab * MAd
        Md = (-b + math.sqrt(b * b - 4 * a * cc)) / (2 * a)
        Md = max(Md, MAd)
        passos += [Step("ν", "Nd/(Ac·fcd)", nu, "", ""),
                   Step("Md,tot (rigidez κ)", "solução de 5h·M² + (h²Nd − Nd·le²/320 − 5h·αb·M1)·M − Nd·h²·αb·M1 = 0",
                        Md, "kN·m", "15.8.3.3.3")]
    return {"lambda": lam, "lambda1": l1, "alpha_b": ab, "M1d_min": M1min, "Md_tot": Md, "nu": nu,
            "passos": passos}


def pilar_retangular(Nd: float, b: float, h: float, lex: float, ley: float, c: Concrete, s: Steel,
                     Mx_topo=0.0, Mx_base=0.0, My_topo=0.0, My_base=0.0, cover_to_bar_center: float = 0.045,
                     n_x: int = 2, n_y: int = 2, metodo: str = "curvatura", tipo: str = "biapoiado",
                     rapido: bool = False) -> dict:
    """Dimensiona pilar retangular b (x) × h (y) com arranjo n_x × n_y barras (cantos incluídos).

    Mx: momento que comprime a face +y (flexão na direção de h); My: comprime a face +x (direção de b).
    Situações de cálculo (17.2.5 / 15.8): seção de extremidade (M1 + mínimo) e seção intermediária
    (2ª ordem em cada direção, com o momento da outra direção) — verificação oblíqua por fibras.
    """
    Ac = b * h
    dir_x = segunda_ordem_direcao(Nd, Mx_topo, Mx_base, h, lex, Ac, c, tipo, metodo=metodo)   # flexão em torno de x usa h
    dir_y = segunda_ordem_direcao(Nd, My_topo, My_base, b, ley, Ac, c, tipo, metodo=metodo)
    for tag, dd in (("[dir. h] ", dir_x), ("[dir. b] ", dir_y)):
        for p in dd["passos"]:
            p.descricao = tag + p.descricao
    Mx1 = max(abs(Mx_topo), abs(Mx_base), dir_x["M1d_min"])
    My1 = max(abs(My_topo), abs(My_base), dir_y["M1d_min"])
    # Envoltória de mínimo (17.2.5 / 11.3.3.4.3): verificar cada direção com o mínimo isolado e as situações reais
    sx = math.copysign(1, Mx_topo if abs(Mx_topo) >= abs(Mx_base) else Mx_base or 1)
    sy = math.copysign(1, My_topo if abs(My_topo) >= abs(My_base) else My_base or 1)
    casos = {
        "extremidade x": (Nd, sx * Mx1, sy * max(abs(My_topo), abs(My_base))),
        "extremidade y": (Nd, sx * max(abs(Mx_topo), abs(Mx_base)), sy * My1),
        "intermediária x (2ª ordem)": (Nd, sx * dir_x["Md_tot"], sy * dir_y["alpha_b"] * max(abs(My_topo), abs(My_base))),
        "intermediária y (2ª ordem)": (Nd, sx * dir_x["alpha_b"] * max(abs(Mx_topo), abs(Mx_base)), sy * dir_y["Md_tot"]),
    }
    sec = RCSection.rectangular(b, h, c, s, cover_to_bar_center, n_x=n_x, n_y=n_y, phi_mm=10.0, n_fib=24 if rapido else 40)
    governa, As_nec = None, 0.0
    detalhe = {}
    for nome, (N, Mx, My) in casos.items():
        r = design_scale(sec, N, Mx, My, n_angles=16, tol=5e-3) if rapido else design_scale(sec, N, Mx, My)
        if not r["ok"]:
            return {"ok": False, "motivo": f"{nome}: {r['motivo']} Aumentar a seção.", "casos": casos}
        detalhe[nome] = r["As"]
        if r["As"] > As_nec:
            governa, As_nec = nome, r["As"]
    As_min = max(0.15 * Nd / s.fyd, 0.004 * Ac)            # 17.3.5.3.1
    As_max = 0.04 * Ac                                     # 17.3.5.3.2 / 17.3.5.2.4 (Em.1:2026: fora das emendas)
    if As_nec < 1e-6:
        governa = "armadura mínima (concreto resiste aos esforços)"
    As_ad = max(As_nec, As_min)
    nbar = len(sec.bars)
    phi_nec = math.sqrt(4 * As_ad / nbar / math.pi) * 1000
    from .materials import BITOLAS
    phi = next((p for p in BITOLAS if p >= max(phi_nec, 10.0)), None)
    passos = dir_x["passos"] + dir_y["passos"] + [
        Step("As necessária (governa: " + governa + ")", "fibras, flexão composta oblíqua", As_nec * 1e4, "cm²", "17.2"),
        Step("As,mín", "máx(0,15·Nd/fyd; 0,4 %·Ac)", As_min * 1e4, "cm²", "17.3.5.3.1"),
        Step("As,máx", "4 %·Ac", As_max * 1e4, "cm²", "17.3.5.3.2")]
    ok = As_ad <= As_max and phi is not None and min(b, h) >= 0.19
    if min(b, h) < 0.19:
        passos.append(Step("Dimensão mínima", "≥ 19 cm (ou 14 cm com γn)", min(b, h) * 100, "cm", "13.2.3"))
    return {"ok": ok, "As_cm2": As_ad * 1e4, "As_nec_cm2": As_nec * 1e4, "governa": governa,
            "arranjo": f"{nbar} φ{phi:g}" if phi else "rever seção", "phi_mm": phi, "n_barras": nbar,
            "casos": {k: tuple(round(v, 2) for v in t) for k, t in casos.items()},
            "As_por_caso_cm2": {k: v * 1e4 for k, v in detalhe.items()},
            "dir_x": dir_x, "dir_y": dir_y, "passos": passos}
