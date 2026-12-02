"""Vigas de concreto armado — ELU (flexão, cortante) e ELS (fissuração, flecha). ABNT NBR 6118:2023.

Unidades: entrada/saída em kN, m, kN·m; áreas de aço em cm² nos relatórios (As_cm2).
Cada função devolve um dict com os resultados e 'passos' (lista de Step) para o memorial.
"""
from __future__ import annotations

import math

from .materials import Concrete, Step, Steel


# ------------------------------------------------------------------ flexão
def as_min_flexao(c: Concrete, s: Steel, bw, h, bf=None, hf=None):
    """Armadura mínima de tração (17.3.5.2.1): Md,mín = 0,8·W0·fctk,sup, com ρ ≥ 0,15 %."""
    if bf is None or hf is None or bf <= bw:
        W0 = bw * h**2 / 6
        Ac = bw * h
    else:   # T: W0 em relação à fibra tracionada (inferior)
        A1, A2 = bf * hf, bw * (h - hf)
        yc = (A1 * (h - hf / 2) + A2 * (h - hf) / 2) / (A1 + A2)     # a partir da base
        I = bf * hf**3 / 12 + A1 * (h - hf / 2 - yc) ** 2 + bw * (h - hf) ** 3 / 12 + A2 * ((h - hf) / 2 - yc) ** 2
        W0 = I / yc
        Ac = A1 + A2
    Mmin = 0.8 * W0 * c.fctk_sup_MPa * 1e3
    d = 0.9 * h
    As_M = Mmin / (s.fyd * 0.9 * d)
    return max(As_M, 0.0015 * Ac), Mmin


def flexao_retangular(Md: float, bw: float, h: float, d: float, c: Concrete, s: Steel,
                      d_linha: float = 0.05, bf: float | None = None, hf: float | None = None) -> dict:
    """Dimensiona As (e As' se preciso) para Md > 0, com bloco retangular (17.2.2).

    Seção T (bf, hf): mesa comprimida; se λx > hf separa mesa e alma.
    Limite de ductilidade x/d ≤ 0,45 (fck ≤ 50) ou 0,35 (14.6.4.3); acima, armadura dupla com x = xlim.
    """
    passos = c.steps()
    sig, lam = c.sigma_rect, c.lam
    fyd = s.fyd
    xlim = c.xd_lim * d
    passos.append(Step("σcd (bloco)", "αc·ηc·fcd", sig / 1e3, "MPa", "17.2.2"))
    passos.append(Step("λ", "0,8 − (fck−50)/400", lam, "", "17.2.2"))
    T = bf is not None and hf is not None and bf > bw

    def M_of_x(x, b):
        return sig * b * lam * x * (d - lam * x / 2)

    def solve_x(M, b):
        a = sig * b * lam**2 / 2
        bq = -sig * b * lam * d
        disc = bq * bq - 4 * a * M
        if disc < 0:
            return None
        return (-bq - math.sqrt(disc)) / (2 * a)

    As2 = 0.0
    if T:
        Mf = M_of_x(hf / lam, bf)
        if Md <= Mf:
            x = solve_x(Md, bf)
            Rc_extra = 0.0
            b_eff = bf
            passos.append(Step("Mesa resiste (λx ≤ hf)", "Md ≤ σcd·bf·hf·(d − hf/2)", Mf, "kN·m", ""))
        else:
            Rf = sig * (bf - bw) * hf
            Mf_ab = Rf * (d - hf / 2)
            x = solve_x(Md - Mf_ab, bw)
            Rc_extra = Rf
            b_eff = bw
            passos.append(Step("Abas da mesa", "Rf = σcd·(bf−bw)·hf", Rf, "kN", ""))
    else:
        x = solve_x(Md, bw)
        Rc_extra = 0.0
        b_eff = bw
    if x is None or x > xlim:
        # armadura dupla
        x = xlim
        Mlim = M_of_x(xlim, b_eff) + Rc_extra * (d - hf / 2 if T else 0)
        dM = Md - Mlim
        eps_s2 = c.eps_cu * (x - d_linha) / x
        sig_s2 = min(s.Es * eps_s2, fyd) - sig
        As2 = dM / (sig_s2 * (d - d_linha))
        As1 = (sig * b_eff * lam * x + Rc_extra + dM / (d - d_linha)) / fyd
        passos += [Step("x limite", "x/d·d", xlim, "m", "14.6.4.3"),
                   Step("Momento limite", "Mlim", Mlim, "kN·m", ""),
                   Step("As' (compressão)", "ΔM/(σs'·(d−d'))", As2 * 1e4, "cm²", "")]
        dominio = "3 (armadura dupla)"
    else:
        As1 = (sig * b_eff * lam * x + Rc_extra) / fyd
        dominio = "2" if x < c.eps_cu / (c.eps_cu + s.eps_su) * d else "3"
    Asmin, Mmin = as_min_flexao(c, s, bw, h, bf, hf)
    As_final = max(As1, Asmin)
    Ac = bw * h if not T else bf * hf + bw * (h - hf)
    passos += [Step("x (LN)", "equilíbrio do bloco retangular", x, "m", "17.2.2"),
               Step("x/d", "x/d", x / d, "", f"≤ {c.xd_lim} (14.6.4.3)"),
               Step("As calculada", "Rc/fyd", As1 * 1e4, "cm²", ""),
               Step("As,mín", "máx(Md,mín/(fyd·z); 0,15 %·Ac)", Asmin * 1e4, "cm²", "17.3.5.2.1"),
               Step("As adotada (mín.)", "máx(As; As,mín)", As_final * 1e4, "cm²", "")]
    ok_max = (As_final + As2) <= 0.04 * Ac
    passos.append(Step("As + As' ≤ 4 % Ac", "4 %·Ac", 0.04 * Ac * 1e4, "cm²", "17.3.5.2.4 (Em.1:2026)"))
    return {"As": As_final, "As_cm2": As_final * 1e4, "As_calc": As1, "As2": As2, "As2_cm2": As2 * 1e4, "x": x, "x_d": x / d,
            "dominio": dominio, "As_min_cm2": Asmin * 1e4, "ok": ok_max, "passos": passos}


# ------------------------------------------------------------------ cortante
def cortante_modelo1(Vsd: float, bw: float, d: float, c: Concrete, s: Steel, alpha_graus: float = 90.0) -> dict:
    """Modelo de cálculo I (17.4.2.2), θ = 45°, flexão simples.

    VRd2 = 0,27·αv2·fcd·bw·d; Vc = Vc0 = 0,6·fctd·bw·d; Asw/s = (Vsd − Vc)/(0,9·d·fywd·(sen α + cos α)).
    fywd ≤ 435 MPa (17.4.2.2). ρsw,mín = 0,2·fctm/fywk (17.4.1.1.1).
    CONFERIR: a NBR 6118:2023 revisou a redação de 17.4.2.2 — validar com o texto oficial.
    """
    a = math.radians(alpha_graus)
    av2 = 1 - c.fck / 250
    VRd2 = 0.27 * av2 * c.fcd * bw * d
    Vc = 0.6 * c.fctd * bw * d
    fywd = min(s.fyd, 435e3)
    Vsw = max(Vsd - Vc, 0.0)
    Asw_s = Vsw / (0.9 * d * fywd * (math.sin(a) + math.cos(a)))
    rho_min = 0.2 * c.fctm_MPa / s.fyk
    Asw_s_min = rho_min * bw * math.sin(a)
    Asw_s_ad = max(Asw_s, Asw_s_min)
    smax = min(0.6 * d, 0.30) if Vsd <= 0.67 * VRd2 else min(0.3 * d, 0.20)
    passos = [Step("αv2", "1 − fck/250", av2, "", "17.4.2.2"),
              Step("VRd2", "0,27·αv2·fcd·bw·d", VRd2, "kN", "17.4.2.2"),
              Step("Vc = Vc0", "0,6·fctd·bw·d", Vc, "kN", "17.4.2.2"),
              Step("Vsw", "Vsd − Vc", Vsw, "kN", ""),
              Step("Asw/s calculada", "Vsw/(0,9·d·fywd·(sen α+cos α))", Asw_s * 1e4, "cm²/m", ""),
              Step("Asw/s mínima", "0,2·fctm/fywk·bw·sen α", Asw_s_min * 1e4, "cm²/m", "17.4.1.1.1"),
              Step("s máx", "0,6d ≤ 30 cm ou 0,3d ≤ 20 cm", smax * 100, "cm", "18.3.3.2")]
    return {"ok": Vsd <= VRd2, "VRd2": VRd2, "Vc": Vc, "Asw_s": Asw_s_ad, "Asw_s_cm2_m": Asw_s_ad * 1e4,
            "s_max": smax, "passos": passos}


def estribos(Asw_s_m2_m: float, s_max: float, ramos: int = 2, phis=(5.0, 6.3, 8.0, 10.0)):
    """Escolhe φ e espaçamento de estribos (múltiplos de 1 cm, ≤ s_max)."""
    from .materials import bar_area
    for phi in phis:
        s = ramos * bar_area(phi) / Asw_s_m2_m if Asw_s_m2_m > 0 else s_max
        s = math.floor(min(s, s_max) * 100) / 100
        if s >= 0.07:
            return {"phi_mm": phi, "s_m": s, "ramos": ramos, "texto": f"φ{phi:g} c/{s*100:.0f} ({ramos} ramos)"}
    return {"phi_mm": None, "texto": "Revisar seção: estribos muito densos."}


# ------------------------------------------------------------------ ELS
def estadio2_retangular(bw, d, As, c: Concrete, s: Steel, As2: float = 0.0, d2: float = 0.0):
    """Linha neutra e inércia no estádio II puro (seção retangular), αe = Es/Ecs."""
    ae = s.Es / c.Ecs
    a = bw / 2
    b = ae * (As + As2)
    cc = -ae * (As * d + As2 * d2)
    x = (-b + math.sqrt(b * b - 4 * a * cc)) / (2 * a)
    I2 = bw * x**3 / 3 + ae * As * (d - x) ** 2 + ae * As2 * (x - d2) ** 2
    return x, I2, ae


def fissuracao(Mk_freq: float, bw, h, d, As, phi_mm, c: Concrete, s: Steel, caa: int = 2,
               cobrimento: float = 0.03, s_barras: float | None = None) -> dict:
    """Abertura de fissuras wk (17.3.3.2) na combinação frequente; limites da tabela 13.4 (CA)."""
    x, I2, ae = estadio2_retangular(bw, d, As, c, s)
    sig_s = ae * Mk_freq * (d - x) / I2
    phi = phi_mm / 1000
    # área de envolvimento Acr: 7,5φ em torno da barra, limitada pela face (simplificação: retângulo bw × (c + 7,5φ + φ/2))
    hcr = min(h - x, (h - d) + 7.5 * phi)
    rho_r = As / (bw * hcr)
    w1 = phi / (12.5 * s.eta1) * sig_s / s.Es * 3 * sig_s / c.fctm
    w2 = phi / (12.5 * s.eta1) * sig_s / s.Es * (4 / rho_r + 45)
    wk = min(w1, w2)
    lim = {1: 0.4e-3, 2: 0.3e-3, 3: 0.3e-3, 4: 0.2e-3}[caa]
    passos = [Step("αe", "Es/Ecs", ae, "", "17.3.3.2"),
              Step("x (estádio II)", "bw·x²/2 = αe·As·(d−x)", x, "m", ""),
              Step("σs", "αe·M·(d−x)/I_II", sig_s / 1e3, "MPa", "17.3.3.2"),
              Step("ρr", "As/Acr", rho_r, "", "17.3.3.2"),
              Step("w1", "φ/(12,5η1)·σs/Es·3σs/fctm", w1 * 1e3, "mm", "17.3.3.2"),
              Step("w2", "φ/(12,5η1)·σs/Es·(4/ρr + 45)", w2 * 1e3, "mm", "17.3.3.2"),
              Step("wk", "mín(w1, w2)", wk * 1e3, "mm", f"≤ {lim*1e3:.1f} mm (tab. 13.4, CAA {caa})")]
    return {"wk_mm": wk * 1e3, "lim_mm": lim * 1e3, "ok": wk <= lim, "sigma_s_MPa": sig_s / 1e3, "passos": passos}


def xi_fluencia(t_meses: float) -> float:
    """ξ(t) da flecha diferida (17.3.2.1.2)."""
    return 2.0 if t_meses > 70 else 0.68 * 0.996**t_meses * t_meses**0.32


def flecha(a_elastica_Ic: float, Ma_qp: float, bw, h, d, As, c: Concrete, s: Steel, vao: float,
           As2: float = 0.0, t0_meses: float = 1.0, t_meses: float = 70.1, secao: str = "retangular",
           limite: float = 250.0) -> dict:
    """Flecha total (17.3.2.1): imediata com rigidez equivalente de Branson e diferida αf.

    a_elastica_Ic: flecha da análise elástica com a inércia bruta Ic e E = Ecs, combinação quase permanente
                   (ex.: v(x) do motor com Section.rectangle e Material(Ecs)).
    Ma_qp: momento máximo no vão na combinação quase permanente.
    Mr = α·fct·Ic/yt, α = 1,5 (retangular) ou 1,2 (T), fct = fctm (deformações).
    CONFERIR: o item 17.3.2.1.1 teve redação revisada em 2023 e na Emenda 1:2026 (ponderação de rigidez nos vãos).
    """
    Ic = bw * h**3 / 12
    yt = h / 2
    alpha = 1.5 if secao == "retangular" else 1.2
    Mr = alpha * c.fctm * Ic / yt
    x2, I2, _ = estadio2_retangular(bw, d, As, c, s, As2)
    if Ma_qp <= Mr:
        Ieq = Ic
    else:
        r = (Mr / Ma_qp) ** 3
        Ieq = min(r * Ic + (1 - r) * I2, Ic)
    a_i = a_elastica_Ic * Ic / Ieq
    rho2 = As2 / (bw * d)
    af = (xi_fluencia(t_meses) - xi_fluencia(t0_meses)) / (1 + 50 * rho2)
    a_tot = a_i * (1 + af)
    lim = vao / limite
    passos = [Step("Mr", "α·fctm·Ic/yt", Mr, "kN·m", "17.3.1"),
              Step("I_II", "estádio II puro", I2, "m⁴", ""),
              Step("Ieq (Branson)", "(Mr/Ma)³·Ic + [1−(Mr/Ma)³]·I_II ≤ Ic", Ieq, "m⁴", "17.3.2.1.1"),
              Step("Flecha imediata", "a_el·Ic/Ieq", a_i * 1e3, "mm", ""),
              Step("αf", "Δξ/(1+50ρ')", af, "", "17.3.2.1.2"),
              Step("Flecha total", "a_i·(1+αf)", a_tot * 1e3, "mm", f"≤ L/{limite:g} = {lim*1e3:.1f} mm (tab. 13.3)")]
    return {"a_imediata_mm": a_i * 1e3, "alpha_f": af, "a_total_mm": a_tot * 1e3, "lim_mm": lim * 1e3,
            "ok": a_tot <= lim, "Ieq": Ieq, "Ic": Ic, "Mr": Mr, "passos": passos}
