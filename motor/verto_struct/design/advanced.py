"""Concreto armado — torção (17.5) e pilares esbeltos 90 < λ ≤ 140 (15.8.3.3.4 e 15.8.4). NBR 6118:2023 + Em.1:2026."""
from __future__ import annotations

import math

import numpy as np

from .materials import Concrete, Step, Steel
from .section import RCSection, m_n_1r_curve


def torcao_retangular(TSd: float, VSd: float, bw: float, h: float, c1: float, c: Concrete, s: Steel,
                      VRd2: float | None = None) -> dict:
    """Torção de compatibilidade/equilíbrio em seção retangular, treliça espacial θ = 45° (modelo I).

    he = A/u, com he ≥ 2c1; se A/u < 2c1, he = A/u ≤ bw − 2c1 (17.5.1.4.1, Emenda 1:2026).
    TRd2 = 0,50·αv2·fcd·Ae·he·sen 2θ; A90/s = TSd/(2·Ae·fywd); Asl/ue = TSd/(2·Ae·fywd).
    Interação com cortante: VSd/VRd2 + TSd/TRd2 ≤ 1 (17.7.2.2).
    """
    A, u = bw * h, 2 * (bw + h)
    he = A / u
    if he < 2 * c1:
        he = min(A / u, bw - 2 * c1)
    Ae = (bw - he) * (h - he)
    ue = 2 * ((bw - he) + (h - he))
    av2 = 1 - c.fck / 250
    TRd2 = 0.50 * av2 * c.fcd * Ae * he * 1.0
    fywd = min(s.fyd, 435e3)
    A90_s = TSd / (2 * Ae * fywd)
    Asl_ue = TSd / (2 * Ae * fywd)
    rho_min = 0.2 * c.fctm_MPa / s.fyk
    A90_s = max(A90_s, rho_min * bw / 2)     # por ramo (estribo fechado): ρsw,mín·bw/2 — CONFERIR critério do projeto
    Asl = max(Asl_ue * ue, rho_min * he * ue)
    inter = (VSd / VRd2 if VRd2 else 0.0) + TSd / TRd2
    passos = [Step("he", "A/u (≥ 2c1; se A/u < 2c1 → ≤ bw − 2c1)", he * 100, "cm", "17.5.1.4.1 (Em.1:2026)"),
              Step("Ae, ue", "(bw−he)(h−he); 2[(bw−he)+(h−he)]", Ae, f"m² / {ue:.3f} m", "17.5.1.4.1"),
              Step("TRd2", "0,50·αv2·fcd·Ae·he·sen 2θ", TRd2, "kN·m", "17.5.1.5"),
              Step("A90/s (1 ramo)", "TSd/(2·Ae·fywd)", A90_s * 1e4, "cm²/m", "17.5.1.6"),
              Step("Asl total", "TSd·ue/(2·Ae·fywd)", Asl * 1e4, "cm²", "17.5.1.6"),
              Step("Interação V + T", "VSd/VRd2 + TSd/TRd2 ≤ 1", inter, "", "17.7.2.2")]
    return {"ok": TSd <= TRd2 and inter <= 1.0, "TRd2": TRd2, "A90_s_cm2_m": A90_s * 1e4, "Asl_cm2": Asl * 1e4,
            "interacao": inter, "passos": passos}


def excentricidade_fluencia(Nsg: float, Msg: float, ea: float, le: float, Ic: float, c: Concrete, phi: float = 2.0):
    """e_cc (15.8.4): (Msg/Nsg + ea)·(2,718^(φ·Nsg/(Ne − Nsg)) − 1), Ne = 10·Eci·Ic/le². Nsg, Msg: quase permanente."""
    Ne = 10 * c.Eci * Ic / le**2
    if Nsg >= Ne:
        raise ValueError("Nsg ≥ Ne: instabilidade por fluência.")
    return (Msg / Nsg + ea) * (2.718 ** (phi * Nsg / (Ne - Nsg)) - 1), Ne


def pilar_padrao_mn1r(sec: RCSection, Nd: float, M1d_A: float, alpha_b: float, le: float, h: float,
                      e_cc: float = 0.0, angle: float = math.pi / 2, stress_factor: float = 1.0) -> dict:
    """Pilar-padrão acoplado a diagramas M, N, 1/r (15.8.3.3.4), λ ≤ 140.

    Resolve Md,tot = αb·(M1d,A + Nd·e_cc) + Nd·le²/10·(1/r)(Md,tot) com a curva M–1/r da seção para N = Nd.
    stress_factor: 1,0 = diagrama de cálculo (conservador). CONFERIR com 15.3.1 o diagrama prescrito
    para a relação M–N–1/r (tensão de pico e γf3).
    """
    lam = le / (h / math.sqrt(12))
    if lam > 140:
        raise ValueError("λ > 140: exige método geral (15.8.3.2).")
    curve = m_n_1r_curve(sec, Nd, angle, stress_factor, n=120)
    k, Mc = curve[:, 0], curve[:, 1]
    Mmax = Mc.max()
    M1 = max(M1d_A + Nd * e_cc, Nd * (0.015 + 0.03 * h))
    base = alpha_b * (M1d_A + Nd * e_cc)
    base = max(base, 0.0)
    kappa_of = lambda M: float(np.interp(M, Mc[: int(np.argmax(Mc)) + 1], k[: int(np.argmax(Mc)) + 1]))
    g = lambda M: base + Nd * le**2 / 10 * kappa_of(M) - M
    if g(Mmax * 0.999) > 0:
        return {"ok": False, "motivo": "Sem equilíbrio: o pilar não resiste (instabilidade ou ruptura).",
                "lambda": lam, "M_resistente_max": Mmax, "curva": curve}
    lo, hi = 0.0, Mmax * 0.999
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    Md = max(0.5 * (lo + hi), M1)
    passos = [Step("λ", "le/i", lam, "", "15.8.2"),
              Step("e_cc (fluência)", "15.8.4", e_cc * 100, "cm", "15.8.4"),
              Step("M máx da curva M–1/r (N = Nd)", "seção por fibras", Mmax, "kN·m", "15.3.1 — CONFERIR diagrama"),
              Step("Md,tot", "αb·M1 + Nd·le²/10·(1/r)(Md,tot)", Md, "kN·m", "15.8.3.3.4"),
              Step("1/r em Md,tot", "curva M–1/r", kappa_of(Md), "1/m", "")]
    return {"ok": True, "Md_tot": Md, "lambda": lam, "M_resistente_max": Mmax, "curva": curve, "passos": passos}
