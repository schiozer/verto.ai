"""Ligações metálicas — ABNT NBR 8800:2008 (mantida na revisão 2024 nestes itens — CONFERIR).

* Parafusos (6.3): cisalhamento, tração, interação, pressão de contato/rasgamento entre furo e borda.
* Soldas de filete (6.2): metal da solda e metal-base.
* Ligação flexível viga–pilar com chapa simples (shear tab) soldada no apoio e parafusada na alma da viga:
  parafusos, contato na chapa e na alma, escoamento e ruptura por cisalhamento, colapso por rasgamento (6.5.6) e solda.
* Placa de base de pilar I sob N de compressão + M + V (método do AISC Design Guide 1, 2ª ed., com as resistências
  da NBR 8800 e NBR 6118): pressão no concreto, espessura da placa, chumbadores à tração e ao cisalhamento.

Unidades: kN, mm na entrada de dimensões de ligação; tensões em MPa. Resultados em kN e mm.
"""
from __future__ import annotations

import math

from .materials import Step

GA1, GA2, GW2 = 1.10, 1.35, 1.35
PARAFUSOS = {"A307": 415.0, "A325": 825.0, "A490": 1035.0, "ISO 8.8": 800.0, "ISO 10.9": 1000.0}
CHUMBADORES = {"ASTM F1554 Gr36": (250.0, 400.0), "ASTM F1554 Gr55": (380.0, 517.0), "SAE 1020": (210.0, 380.0)}
ACOS = {"A36": (250.0, 400.0), "A572 Gr50": (345.0, 450.0), "ASTM A36": (250.0, 400.0)}
ELETRODOS = {"E60": 415.0, "E70": 485.0}


def fub(classe: str, d: float) -> float:
    f = PARAFUSOS[classe]
    return 725.0 if classe == "A325" and d > 25.4 else f


def parafuso(d: float, classe: str = "A325", rosca_no_plano: bool = True, planos: int = 1) -> dict:
    """Resistências de um parafuso [kN]: Fv,Rd por plano × planos (6.3.3.2) e Ft,Rd (6.3.3.1)."""
    Ab = math.pi * d**2 / 4
    fu = fub(classe, d)
    Fv = (0.4 if rosca_no_plano else 0.5) * Ab * fu / GA2 / 1000 * planos
    Ft = 0.75 * Ab * fu / GA2 / 1000
    return {"Ab": Ab, "fub": fu, "Fv": Fv, "Ft": Ft}


def contato(d: float, t: float, fu: float, lf: float) -> float:
    """Fc,Rd = 1,2·lf·t·fu/γa2 ≤ 2,4·db·t·fu/γa2 (6.3.3.3, deformação do furo considerada) [kN]."""
    return min(1.2 * lf * t * fu, 2.4 * d * t * fu) / GA2 / 1000


def interacao(Ft_sd: float, Fv_sd: float, Ft_rd: float, Fv_rd: float) -> float:
    """(Ft/FtRd)² + (Fv/FvRd)² (6.3.3.4)."""
    return (Ft_sd / Ft_rd) ** 2 + (Fv_sd / Fv_rd) ** 2


def solda_filete(perna: float, L: float, eletrodo: str = "E70", fy_base: float = 250.0, t_base: float | None = None) -> dict:
    """Filete de perna 'perna' [mm] e comprimento L [mm]: Fw,Rd = 0,60·Aw·fw/γw2 e metal-base 0,60·AMB·fy/γa1 [kN]."""
    Aw = 0.707 * perna * L
    Fw = 0.60 * Aw * ELETRODOS[eletrodo] / GW2 / 1000
    Fmb = 0.60 * (t_base or perna) * L * fy_base / GA1 / 1000
    return {"Aw": Aw, "Fw": Fw, "Fmb": Fmb, "Frd": min(Fw, Fmb)}


def perna_minima(t_mais_espessa: float) -> float:
    """Perna mínima do filete (tabela 10): 3 mm até 6,35; 5 até 12,5; 6 até 19; 8 acima."""
    return 3.0 if t_mais_espessa <= 6.35 else 5.0 if t_mais_espessa <= 12.5 else 6.0 if t_mais_espessa <= 19.0 else 8.0


def chapa_simples(Vd: float, n: int, d: float, classe: str, t_ch: float, h_ch: float, tw: float, aco_ch: str = "A36",
                  aco_viga: str = "A572 Gr50", s: float = 75.0, e_v: float = 40.0, e_h: float = 40.0,
                  perna: float = 6.0, eletrodo: str = "E70", rosca_no_plano: bool = True) -> dict:
    """Ligação flexível viga–apoio por chapa simples soldada no apoio (2 filetes verticais) e n parafusos numa
    coluna na alma da viga. Vd [kN]; dimensões em mm. Excentricidade e_h + (folga) dos parafusos à solda
    considerada na solda (cisalhamento + momento, vetorial elástico)."""
    fy_c, fu_c = ACOS[aco_ch]
    fy_v, fu_v = ACOS[aco_viga]
    dh = d + 1.5
    dn = d + 3.5                                  # para área líquida: furo + 2 mm (5.2.4.1)
    p = parafuso(d, classe, rosca_no_plano)
    Fv_b = Vd / n
    lf_borda = e_v - dh / 2
    lf_int = s - dh
    Fc_ch = min(contato(d, t_ch, fu_c, lf_borda), contato(d, t_ch, fu_c, lf_int))
    Fc_al = contato(d, tw, fu_v, lf_int)         # alma: borda superior da viga longe (só furos internos)
    Fb = min(p["Fv"], Fc_ch, Fc_al)
    # chapa: escoamento e ruptura por cisalhamento, colapso por rasgamento (bloco: borda inferior + linha dos furos)
    Ag = h_ch * t_ch
    Anv = (h_ch - n * dn) * t_ch
    V_esc = 0.60 * Ag * fy_c / GA1 / 1000
    V_rup = 0.60 * Anv * fu_c / GA2 / 1000
    Agv = (h_ch - e_v) * t_ch
    Anv_b = (h_ch - e_v - (n - 0.5) * dn) * t_ch
    Ant = (e_h - dn / 2) * t_ch
    Cts = 1.0
    V_bloco = min(0.6 * fu_c * Anv_b + Cts * fu_c * Ant, 0.6 * fy_c * Agv + Cts * fu_c * Ant) / GA2 / 1000
    # solda: 2 filetes de altura h_ch; excentricidade = e_h (dos parafusos à face do apoio) + 10 mm de folga
    ecc = e_h + 10.0
    Lw = h_ch
    fw_unit = 0.60 * 0.707 * perna * ELETRODOS[eletrodo] / GW2 / 1000          # kN/mm por filete
    fmb_unit = 0.60 * t_ch / 2 * fy_c / GA1 / 1000                              # metal-base (chapa) por filete
    r_unit = min(fw_unit, fmb_unit)
    v = Vd / (2 * Lw)
    m = Vd * ecc / (2 * Lw**2 / 6)
    f_res = math.hypot(v, m)
    perna_min = perna_minima(max(t_ch, 12.5))
    passos = [Step("Parafuso: Fv,Rd", f"{'0,4' if rosca_no_plano else '0,5'}·Ab·fub/1,35 ({classe}, d = {d:g} mm)", p["Fv"], "kN", "6.3.3.2"),
              Step("Contato na chapa (borda / interno)", "1,2·lf·t·fu/1,35 ≤ 2,4·d·t·fu/1,35", Fc_ch, "kN", "6.3.3.3"),
              Step("Contato na alma da viga", "idem, t = tw", Fc_al, "kN", "6.3.3.3"),
              Step("Força por parafuso / resistência", f"Vd/n = {Fv_b:.1f} kN", Fv_b / Fb, "(utilização)", "6.3.3"),
              Step("Chapa: escoamento por cisalhamento", "0,60·Ag·fy/1,10", V_esc, "kN", "6.5.5"),
              Step("Chapa: ruptura por cisalhamento", "0,60·Anv·fu/1,35", V_rup, "kN", "6.5.5"),
              Step("Chapa: colapso por rasgamento", "(0,6·fu·Anv + Cts·fu·Ant)/1,35 ≤ (0,6·fy·Agv + Cts·fu·Ant)/1,35", V_bloco, "kN", "6.5.6"),
              Step("Solda (2 filetes): força resultante por mm", f"√(v² + m²), e = {ecc:.0f} mm", f_res, f"kN/mm (resistência {r_unit:.3f})", "6.2.5"),
              Step("Perna mínima do filete", "tabela 10", perna_min, "mm", "6.2.6.2")]
    utils = {"parafusos": Fv_b / Fb, "chapa": Vd / min(V_esc, V_rup, V_bloco), "solda": f_res / r_unit}
    avisos = []
    if s < 3 * d:
        avisos.append(f"Espaçamento {s:.0f} mm < 3d = {3 * d:.0f} mm (6.3.9).")
    if e_v < 1.75 * d or e_h < 1.75 * d:
        avisos.append("Distância do furo à borda abaixo de ≈ 1,75d — conferir a tabela 14 da NBR 8800 (borda cortada).")
    if perna < perna_min:
        avisos.append(f"Perna do filete {perna:g} mm abaixo da mínima ({perna_min:g} mm).")
    if t_ch > d / 2 + 1.5:
        avisos.append("Chapa simples espessa (t > d/2 + 1,5 mm): a ligação perde capacidade de rotação — conferir ductilidade.")
    if (n - 1) * s + 2 * e_v > h_ch + 1e-6:
        avisos.append("Os parafusos não cabem na altura da chapa informada.")
    ok = max(utils.values()) <= 1 and not any("não cabem" in a for a in avisos)
    return {"ok": bool(ok), "util": utils, "Fb": Fb, "V_chapa": min(V_esc, V_rup, V_bloco), "solda_unit": r_unit,
            "passos": passos, "avisos": avisos}


def placa_base(Nd: float, Md: float, Vd: float, d: float, bf: float, N: float, B: float, fck: float,
               aco_placa: str = "A36", n_chumb_lado: int = 2, d_chumb: float = 25.0, chumbador: str = "ASTM F1554 Gr36",
               f_chumb: float | None = None, A2_A1: float = 1.0, mu: float = 0.4) -> dict:
    """Placa de base N × B [mm] (N na direção da altura d do perfil) sob Nd (compressão > 0) [kN], Md [kN·m] e Vd [kN].

    Método do AISC DG1 (2ª ed.): pressão uniforme q = σc,Rd·B no comprimento comprimido Y; com excentricidade
    grande, tração T nos chumbadores do lado oposto. σc,Rd = fck/(γc·γn)·√(A2/A1) ≤ fck/γc, γn = 1,4
    (NBR 8800, 6.6 — CONFERIR). Espessura: t = l·√(2·σ·γa1/fy) no balanço crítico (m, n, λn').
    f_chumb: distância do centro da placa aos chumbadores [mm] (padrão N/2 − 50).
    """
    fy, _ = ACOS[aco_placa]
    fc = min(fck / (1.4 * 1.4) * math.sqrt(max(A2_A1, 1.0)), fck / 1.4)        # MPa
    q = fc * B / 1000                                                            # kN/mm
    e = Md * 1000 / Nd if Nd > 0 else math.inf                                    # mm
    f = f_chumb if f_chumb is not None else N / 2 - 50
    e_crit = N / 2 - Nd / (2 * q)
    T = 0.0
    if e <= e_crit:
        Y = N - 2 * e
        sig = Nd / (Y * B) * 1000                                                 # MPa
        caso = "excentricidade pequena (sem tração nos chumbadores)"
    else:
        a = f + N / 2
        disc = a**2 - 2 * Nd * (e + f) / q
        if disc < 0:
            raise ValueError("Placa pequena para a excentricidade: aumente N ou B (não há solução de equilíbrio).")
        Y = a - math.sqrt(disc)
        T = q * Y - Nd
        sig = fc
        caso = "excentricidade grande (tração nos chumbadores)"
    m_ = (N - 0.95 * d) / 2
    n_ = (B - 0.8 * bf) / 2
    lam_n = math.sqrt(d * bf) / 4
    l = max(m_, n_, lam_n)
    # espessura pela pressão (balanço l, ou Y se menor que m) e pela tração dos chumbadores
    # momento plástico por unidade de largura t²·fy/(4·γa1) ≥ momento do balanço
    if Y >= l:
        t_c = l * math.sqrt(2 * sig * GA1 / fy)
    else:
        t_c = 2 * math.sqrt(sig * Y * (l - Y / 2) * GA1 / fy)
    x_t = f - d / 2                                                               # braço dos chumbadores à face da mesa
    t_t = 2 * math.sqrt(T * 1000 * max(x_t, 0) * GA1 / (B * fy)) if T > 0 else 0.0
    t_req = max(t_c, t_t)
    ch = CHUMBADORES[chumbador]
    Ab = math.pi * d_chumb**2 / 4
    Ft_rd = 0.75 * Ab * ch[1] / GA2 / 1000
    Fv_rd = 0.4 * Ab * ch[1] / GA2 / 1000
    n_total = 2 * n_chumb_lado
    V_atrito = mu * Nd if Nd > 0 else 0.0
    V_ch = max(Vd - V_atrito, 0.0) / n_total
    T_ch = T / n_chumb_lado if n_chumb_lado else T
    inter = interacao(T_ch, V_ch, Ft_rd, Fv_rd) if (T_ch or V_ch) else 0.0
    util_conc = sig / fc
    passos = [Step("σc,Rd (pressão de contato)", "fck/(γc·γn)·√(A2/A1) ≤ fck/γc", fc, "MPa", "NBR 8800 6.6 — CONFERIR"),
              Step("Excentricidade e / crítica", "Md/Nd; N/2 − Nd/(2q)", e, f"/ {e_crit:.0f} mm", "AISC DG1 3.3"),
              Step("Comprimento comprimido Y", caso, Y, "mm", "AISC DG1"),
              Step("Pressão de cálculo", "Nd/(Y·B) ou σc,Rd", sig, "MPa", ""),
              Step("Tração nos chumbadores T", "q·Y − Nd", T, "kN", "AISC DG1 3.4"),
              Step("Balanço crítico l", f"máx(m = {m_:.0f}; n = {n_:.0f}; λn' = {lam_n:.0f})", l, "mm", "AISC DG1 3.1"),
              Step("Espessura (pressão / tração)", "l·√(2σγa1/fy) ou 2√(σY(l − Y/2)γa1/fy); 2√(T·x·γa1/(B·fy))", t_c, f"/ {t_t:.1f} mm", "AISC DG1"),
              Step("Chumbador: Ft,Rd / Fv,Rd", f"0,75·Ab·fu/1,35; 0,4·Ab·fu/1,35 ({chumbador}, d = {d_chumb:g})", Ft_rd, f"/ {Fv_rd:.1f} kN", "6.3.3"),
              Step("Cortante: atrito / por chumbador", f"μ·Nd, μ = {mu:g}; (Vd − atrito)/n", V_atrito, f"/ {V_ch:.1f} kN", "AISC DG1 3.5 — CONFERIR"),
              Step("Interação tração + cortante (chumbador)", "(Ft/FtRd)² + (Fv/FvRd)² ≤ 1", inter, "", "6.3.3.4")]
    ok = inter <= 1 and sig <= fc * (1 + 1e-9)
    return {"ok": bool(ok), "caso": caso, "fc": fc, "e": e, "e_crit": e_crit, "Y": Y, "T": T, "sig": sig, "t_req": t_req,
            "t_com": math.ceil(t_req / 3.15) * 3.15 if t_req else 0.0, "l": l, "Ft_rd": Ft_rd, "Fv_rd": Fv_rd,
            "inter": inter, "V_ch": V_ch, "T_ch": T_ch, "util_conc": util_conc, "passos": passos,
            "avisos": ["Ancoragem dos chumbadores no concreto (arrancamento, cone, fendilhamento) não verificada aqui "
                       "(ACI 318, cap. 17 ou NBR 6118 — CONFERIR). Graute sob a placa ≥ fck da base.",
                       "Solda do pilar na placa: dimensionar para T e V (aba Ligações → chapa simples não cobre este caso)."]}
