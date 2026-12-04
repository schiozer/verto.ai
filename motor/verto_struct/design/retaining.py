"""Muro de arrimo de flexão (perfil em L / T invertido) de concreto armado, por metro de muro.

Geotecnia (NBR 11682:2009 — estabilidade de encostas; fatores mínimos usuais CONFERIR):
  - empuxo ativo de Rankine (terrapleno horizontal, sem coesão, sem água — drenagem obrigatória) no plano vertical
    que passa pela extremidade do talão; Ka = tan²(45° − φ/2);
  - FS tombamento ≥ 2,0; FS deslizamento ≥ 1,5 (μ = tan δ da base; passivo da frente opcional e reduzido);
  - tensões na base: σméd ≤ σadm, σmáx ≤ 1,3·σadm e resultante no núcleo central (base toda comprimida).
Estrutura (NBR 6118:2023): fuste, talão e ponta como balanços; ELU com γf = 1,4 sobre os esforços de serviço;
lajes sem estribos (VRd1, 19.4.1); fissuras na combinação de serviço (empuxo é ação permanente).
A sobrecarga q não é considerada como carga estabilizante sobre o talão (a favor da segurança no tombamento e
deslizamento); entra no cálculo das tensões na base.
"""
from __future__ import annotations

import math

import numpy as np

from .beam import fissuracao
from .materials import Concrete, Step, Steel, bar_area
from .slab import armadura_laje
from .stairs import vrd1_laje

GAMMA_C, GAMMA_F = 25.0, 1.4


def ka_rankine(phi_graus: float) -> float:
    return math.tan(math.radians(45 - phi_graus / 2)) ** 2


def kp_rankine(phi_graus: float) -> float:
    return math.tan(math.radians(45 + phi_graus / 2)) ** 2


def _trapz(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def _pressoes(V, M_toe, B):
    """Resultante a x = M_toe/V da ponta; retorna e, σmáx, σmín, comprimento comprimido e função σ(x)."""
    x = M_toe / V
    e = B / 2 - x
    if abs(e) <= B / 6:
        s1 = V / B * (1 + 6 * e / B)          # junto à ponta (x = 0) quando e > 0
        s2 = V / B * (1 - 6 * e / B)
        f = lambda xx: s1 + (s2 - s1) * xx / B
        return e, max(s1, s2), min(s1, s2), B, f
    Lc = 3 * x if e > 0 else 3 * (B - x)
    smax = 2 * V / Lc
    if e > 0:
        f = lambda xx: max(smax * (1 - xx / Lc), 0.0)
    else:
        f = lambda xx: max(smax * (1 - (B - xx) / Lc), 0.0)
    return e, smax, 0.0, Lc, f


def _arm(M, h, c, s, cob, tipo="negativa"):
    d = h - cob - 0.008
    a = armadura_laje(abs(M), h, d, c, s, tipo)
    phi = float(a["sugestao"].split()[0][1:].replace(",", ".")) if a["sugestao"].startswith("φ") else 12.5
    sp = float(a["sugestao"].split("c/")[1]) / 100 if "c/" in a["sugestao"] else 0.15
    return a, d, phi, bar_area(phi) / sp


def muro_flexao(H: float, hs: float, t_topo: float, t_base: float, ponta: float, talao: float, gamma_s: float,
                phi_s: float, q: float, sigma_adm: float, c: Concrete, s: Steel, delta_base: float | None = None,
                cobrimento: float = 0.04, FS_t: float = 2.0, FS_d: float = 1.5, caa: int = 2,
                h_frente: float = 0.0, fator_passivo: float = 0.5) -> dict:
    """H: altura total (topo do muro ao fundo da base); hs: espessura da base; fuste com face do terrapleno vertical
    e face externa inclinada (t_topo → t_base); ponta/talão: comprimentos a partir das faces do fuste (m);
    γs (kN/m³), φ' (graus) do terrapleno; q (kN/m²); σadm (kPa); delta_base: ângulo de atrito base–solo (padrão 2/3·φ').
    h_frente: altura de solo na frente da ponta, medida do fundo da base; o empuxo passivo dela entra no deslizamento
    reduzido por fator_passivo (padrão 50 % — CONFERIR; use 0 se o solo da frente puder ser escavado)."""
    B = ponta + t_base + talao
    h1 = H - hs
    Ka = ka_rankine(phi_s)
    mu = math.tan(math.radians(delta_base if delta_base is not None else 2 / 3 * phi_s))
    # ---- forças (por m) e braços em relação à ponta (x = 0 na face externa da base)
    x_bf = ponta + t_base                                  # face do fuste do lado do terrapleno
    W_base = GAMMA_C * B * hs
    W_f1 = GAMMA_C * t_topo * h1                           # parte retangular junto ao terrapleno
    W_f2 = GAMMA_C * (t_base - t_topo) * h1 / 2            # parte triangular (face externa inclinada)
    W_solo = gamma_s * talao * h1
    pesos = [("Base", W_base, B / 2), ("Fuste (retângulo)", W_f1, x_bf - t_topo / 2),
             ("Fuste (triângulo)", W_f2, ponta + 2 / 3 * (t_base - t_topo)), ("Solo sobre o talão", W_solo, x_bf + talao / 2)]
    V = sum(p[1] for p in pesos)
    M_est = sum(p[1] * p[2] for p in pesos)
    Ea_s = 0.5 * Ka * gamma_s * H**2
    Ea_q = Ka * q * H
    Hh = Ea_s + Ea_q
    M_tomb = Ea_s * H / 3 + Ea_q * H / 2
    FSt = M_est / M_tomb
    Ep = fator_passivo * 0.5 * kp_rankine(phi_s) * gamma_s * h_frente**2
    FSd = (mu * V + Ep) / Hh
    # ---- tensões na base: com q sobre o talão
    Vq, Mq = V + q * talao, M_est + q * talao * (x_bf + talao / 2)
    e, smax, smin, Lc, sig = _pressoes(Vq, Mq - M_tomb, B)
    ok_geo = FSt >= FS_t and FSd >= FS_d and Vq / B <= sigma_adm and smax <= 1.3 * sigma_adm and abs(e) <= B / 6 + 1e-9
    # ---- fuste: balanço engastado na base, altura h1
    Mf = Ka * gamma_s * h1**3 / 6 + Ka * q * h1**2 / 2
    Vf = Ka * gamma_s * h1**2 / 2 + Ka * q * h1
    a_f, d_f, phi_f, As_f = _arm(GAMMA_F * Mf, t_base, c, s, cobrimento)
    hm = h1 / 2
    Mf_meio = Ka * gamma_s * hm**3 / 6 + Ka * q * hm**2 / 2
    t_meio = t_topo + (t_base - t_topo) / 2
    a_fm, _, _, _ = _arm(GAMMA_F * Mf_meio, t_meio, c, s, cobrimento)
    vr_f = vrd1_laje(d_f, As_f, c)
    fis_f = fissuracao(Mf, 1.0, t_base, d_f, As_f, phi_f, c, s, caa, cobrimento)
    # ---- talão e ponta: integração das cargas nos balanços
    xs = np.linspace(0, B, 2001)
    sg = np.array([sig(x) for x in xs])
    def balanco(x0, x1, carga_cima):
        """Momento na seção x0 (face do fuste) de um balanço entre x0 e x1; carga_cima(x) para baixo (+)."""
        sel = (xs >= min(x0, x1)) & (xs <= max(x0, x1))
        xx = xs[sel]
        w = np.array([carga_cima(x) for x in xx]) - sg[sel]      # resultante para baixo (+)
        return float(_trapz(w * np.abs(xx - x0), xx)), float(_trapz(w, xx))
    M_tal, V_tal = balanco(x_bf, B, lambda x: GAMMA_C * hs + gamma_s * h1 + q)
    M_pon, V_pon = balanco(ponta, 0.0, lambda x: GAMMA_C * hs)
    # talão: carga resultante para baixo → tração na face superior; ponta: resultante para cima → tração inferior
    a_t, d_t, phi_t, As_t = _arm(GAMMA_F * max(M_tal, 0), hs, c, s, cobrimento)
    a_p, d_p, phi_p, As_p = _arm(GAMMA_F * max(-M_pon, 0), hs, c, s, cobrimento)
    vr_b = vrd1_laje(d_t, min(As_t, As_p), c)
    fis_t = fissuracao(max(abs(M_tal), 1e-6), 1.0, hs, d_t, As_t, phi_t, c, s, caa, cobrimento)
    ok_est = (a_f["ok"] and a_t["ok"] and a_p["ok"] and GAMMA_F * Vf <= vr_f and
              GAMMA_F * max(abs(V_tal), abs(V_pon)) <= vr_b and fis_f["ok"] and fis_t["ok"])
    passos_geo = [Step("Ka (Rankine)", "tan²(45° − φ/2)", Ka, "", "Rankine"),
                  Step("Empuxo do solo", "½·Ka·γ·H²", Ea_s, "kN/m", "a H/3 da base"),
                  Step("Empuxo da sobrecarga", "Ka·q·H", Ea_q, "kN/m", "a H/2 da base")]
    passos_geo += [Step(f"Peso — {n}", "por m", w, f"kN/m (braço {x:.2f} m)", "") for n, w, x in pesos]
    passos_geo += [Step("Momento estabilizante (ponta)", "Σ W·x", M_est, "kN·m/m", "sem q sobre o talão"),
                   Step("Momento de tombamento", "Ea·H/3 + Eq·H/2", M_tomb, "kN·m/m", ""),
                   Step("FS tombamento", "M_est/M_tomb", FSt, f"(mín. {FS_t:g})", "NBR 11682 — CONFERIR"),
                   Step("Empuxo passivo considerado", f"{fator_passivo:g}·½·Kp·γ·h²", Ep, "kN/m", "CONFERIR"),
                   Step("FS deslizamento", "(tan δ·ΣV + Ep)/ΣH", FSd, f"(mín. {FS_d:g}; tan δ = {mu:.3f})", "NBR 11682 — CONFERIR"),
                   Step("Excentricidade na base", "B/2 − (ΣM)/ΣV (com q)", e, f"m (B/6 = {B / 6:.3f})", "núcleo central"),
                   Step("σ máx. / mín. na base", "flexão composta, sem tração", smax, f"/ {smin:.1f} kPa", f"σadm = {sigma_adm:g}; σmáx ≤ 1,3·σadm — CONFERIR")]
    passos_est = [Step("Fuste: Mk na base", "Ka·γ·h³/6 + Ka·q·h²/2", Mf, "kN·m/m", ""),
                  Step("Fuste: Vk na base", "Ka·γ·h²/2 + Ka·q·h", Vf, "kN/m", ""),
                  Step("Fuste: As (face do terrapleno)", "γf = 1,4", a_f["As_cm2_m"], f"cm²/m → {a_f['sugestao']}", "NBR 6118"),
                  Step("Fuste: As a meia altura", "corte de metade das barras", a_fm["As_cm2_m"], f"cm²/m → {a_fm['sugestao']}", "decalagem/ancoragem a verificar"),
                  Step("Fuste: VSd / VRd1", "γf·Vk ≤ VRd1", GAMMA_F * Vf, f"/ {vr_f:.1f} kN/m", "19.4.1"),
                  Step("Fuste: wk", "serviço", fis_f["wk_mm"], f"mm (lim. {fis_f['lim_mm']:.1f})", "17.3.3.2"),
                  Step("Talão: Mk na face do fuste", "∫ (pesos − σ solo)·braço", M_tal, "kN·m/m", "tração em cima"),
                  Step("Talão: As (face superior)", "γf = 1,4", a_t["As_cm2_m"], f"cm²/m → {a_t['sugestao']}", ""),
                  Step("Ponta: Mk na face do fuste", "∫ (σ solo − peso)·braço", -M_pon, "kN·m/m", "tração embaixo"),
                  Step("Ponta: As (face inferior)", "γf = 1,4", a_p["As_cm2_m"], f"cm²/m → {a_p['sugestao']}", ""),
                  Step("Base: VSd máx. / VRd1", "γf·Vk ≤ VRd1", GAMMA_F * max(abs(V_tal), abs(V_pon)), f"/ {vr_b:.1f} kN/m", "19.4.1")]
    sec = armadura_laje(0.0, t_base, d_f, c, s, "secundaria")
    As_dist = max(sec["As_cm2_m"], 0.2 * a_f["As_cm2_m"])
    return {"ok": bool(ok_geo and ok_est), "ok_geo": bool(ok_geo), "ok_est": bool(ok_est), "B": B, "Ka": Ka,
            "FS_tomb": FSt, "FS_desl": FSd, "e": e, "sigma_max": smax, "sigma_min": smin, "sigma_med": Vq / B,
            "L_comprimido": Lc, "Ep": Ep, "Ea": Ea_s, "Eq": Ea_q, "V": V,
            "fuste": {"Mk": Mf, "Vk": Vf, "As": a_f["As_cm2_m"], "sug": a_f["sugestao"], "sug_meio": a_fm["sugestao"],
                      "As_dist": As_dist, "wk": fis_f["wk_mm"]},
            "talao": {"Mk": M_tal, "As": a_t["As_cm2_m"], "sug": a_t["sugestao"]},
            "ponta": {"Mk": -M_pon, "As": a_p["As_cm2_m"], "sug": a_p["sugestao"]},
            "geo": {"H": H, "hs": hs, "t_topo": t_topo, "t_base": t_base, "ponta": ponta, "talao": talao},
            "passos_geo": passos_geo, "passos_est": passos_est}
