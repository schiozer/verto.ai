"""Lajes especiais: nervurada (uni e bidirecional) e faixa de laje protendida com cordoalha engraxada.

Laje nervurada (NBR 6118:2023 — CONFERIR numeração):
  - limites geométricos (13.2.4.2): mesa hf ≥ máx(4 cm; distância livre entre nervuras/15); nervura bw ≥ 5 cm;
  - espaçamento entre eixos (14.7.7): ≤ 65 cm dispensa a flexão da mesa e a cortante das nervuras segue o critério
    de laje; 65–110 cm verifica a mesa e a cortante como viga; > 110 cm a mesa é laje maciça sobre grelha de vigas;
  - bidirecional: placa MEF (MITC4) com espessura equivalente de mesma inércia por metro; momento por nervura = m·s;
  - unidirecional: nervura como viga T biapoiada/engastada (fórmulas fechadas);
  - flexão em seção T (mesa comprimida) no positivo e retangular bw × h no negativo (sem capa inferior);
  - flecha: Branson com seção T (α = 1,2), fluência αf (17.3.2.1).
Faixa protendida (pós-tração não aderente, cordoalha engraxada):
  - cabo parabólico por vão; método do balanceamento de cargas (Lin): w_b = 8·P·f/L²;
  - momentos de protensão pelo motor (incluem os hiperestáticos); M_hip = M_b − P·e;
  - tensões de serviço, ELU com Δσp de cabos não aderentes (17.2.4.? — CONFERIR) e armadura passiva complementar.
"""
from __future__ import annotations

import math

import numpy as np

from ..model import Material, Model, Section
from ..solver import solve
from .beam import cortante_modelo1, estadio2_retangular, flexao_retangular, xi_fluencia
from .combos import PSI
from .materials import Concrete, Step, Steel, bar_area, choose_bars
from .stairs import vrd1_laje

GAMMA_C = 25.0


# ====================================================================== seção T
def props_T(bf, hf, bw, h):
    A = bf * hf + bw * (h - hf)
    yc = (bf * hf * hf / 2 + bw * (h - hf) * (hf + (h - hf) / 2)) / A          # do topo
    Ic = bf * hf**3 / 12 + bf * hf * (yc - hf / 2) ** 2 + bw * (h - hf) ** 3 / 12 + bw * (h - hf) * (hf + (h - hf) / 2 - yc) ** 2
    return A, yc, Ic, h - yc


def estadio2_T(bf, hf, bw, d, As, ae):
    """LN e inércia no estádio II puro, mesa comprimida."""
    a = bf / 2
    x = (-ae * As + math.sqrt((ae * As) ** 2 + 4 * a * ae * As * d)) / (2 * a)
    if x <= hf:
        return x, bf * x**3 / 3 + ae * As * (d - x) ** 2
    # LN na alma: (bf−bw)hf(x−hf/2) + bw x²/2 = ae As (d−x)
    A2, B2, C2 = bw / 2, (bf - bw) * hf + ae * As, -((bf - bw) * hf * hf / 2 + ae * As * d)
    x = (-B2 + math.sqrt(B2 * B2 - 4 * A2 * C2)) / (2 * A2)
    I2 = (bf - bw) * hf**3 / 12 + (bf - bw) * hf * (x - hf / 2) ** 2 + bw * x**3 / 3 + ae * As * (d - x) ** 2
    return x, I2


def flecha_T(a_el, Ma, bf, hf, bw, h, d, As, c: Concrete, s: Steel, vao, limite=250.0):
    A, yc, Ic, yt = props_T(bf, hf, bw, h)
    Mr = 1.2 * c.fctm * Ic / yt
    _, I2 = estadio2_T(bf, hf, bw, d, As, s.Es / c.Ecs)
    Ieq = Ic if Ma <= Mr else min((Mr / Ma) ** 3 * Ic + (1 - (Mr / Ma) ** 3) * I2, Ic)
    a_i = a_el * Ic / Ieq
    af = xi_fluencia(70.1) - xi_fluencia(1.0)
    a_t = a_i * (1 + af)
    lim = vao / limite
    passos = [Step("Ic (seção T)", "mesa + nervura", Ic, "m⁴", ""),
              Step("Mr", "1,2·fctm·Ic/yt (seção T)", Mr, "kN·m", "17.3.1"),
              Step("I_II (seção T)", "estádio II puro", I2, "m⁴", ""),
              Step("Ieq (Branson)", "(Mr/Ma)³·Ic + [1 − (Mr/Ma)³]·I_II", Ieq, "m⁴", "17.3.2.1.1"),
              Step("Flecha imediata / total", "a_el·Ic/Ieq; ×(1 + αf)", a_i * 1e3, f"/ {a_t * 1e3:.1f} mm", f"≤ L/{limite:g} = {lim * 1e3:.1f} mm")]
    return {"a_total_mm": a_t * 1e3, "lim_mm": lim * 1e3, "ok": a_t <= lim, "passos": passos}


def _barras(As, phis=(8.0, 10.0, 12.5, 16.0, 20.0)):
    op = choose_bars(As, phis=phis, n_min=1, n_max=4)
    return f"{op[0][0]} φ{op[0][1]:g}" if op else "rever"


# ====================================================================== laje nervurada
_UNI = {   # (coef M+, coef M−, coef V, coef flecha: a = k·w·L⁴/(E·I))
    ("apoiada", "apoiada"): (1 / 8, 0.0, 1 / 2, 5 / 384),
    ("engastada", "apoiada"): (9 / 128, 1 / 8, 5 / 8, 1 / 185),
    ("engastada", "engastada"): (1 / 24, 1 / 12, 1 / 2, 1 / 384),
}


def laje_nervurada(lx: float, ly: float, tipo: str, s_eixo: float, bw: float, h: float, hf: float, c: Concrete,
                   s: Steel, bordas: tuple = ("apoiada",) * 4, g_rev: float = 1.0, q: float = 2.0,
                   enchimento: float = 0.0, uso: str = "residencial", cobrimento: float = 0.025, n: int = 16) -> dict:
    """Laje nervurada lx × ly (m). tipo 'bi' (cubetas, nervuras nas duas direções) ou 'uni' (nervuras na direção x,
    vão lx; bordas[0], bordas[1] = apoios em x = 0 e x = lx). s_eixo: distância entre eixos das nervuras;
    enchimento: peso do material inerte (kN/m², 0 para cubeta recuperável)."""
    psi = PSI[uso]
    livre = s_eixo - bw
    ok_geo = hf >= max(0.04, livre / 15) - 1e-9 and bw >= 0.05 - 1e-9
    classe = ("≤ 65 cm: dispensa verificação da mesa; cortante como laje" if s_eixo <= 0.65 + 1e-9 else
              "65–110 cm: verificar a mesa à flexão; cortante das nervuras como viga" if s_eixo <= 1.10 + 1e-9 else
              "> 110 cm: mesa como laje maciça apoiada em grelha de vigas")
    # peso próprio por m²
    hn = h - hf
    if tipo == "bi":
        vol = hf + (2 * bw * hn * s_eixo - bw * bw * hn) / s_eixo**2
    else:
        vol = hf + bw * hn / s_eixo
    pp = GAMMA_C * vol + enchimento
    w_k = pp + g_rev + q
    w_d = 1.4 * w_k
    w_qp = pp + g_rev + psi[2] * q
    w_fr = pp + g_rev + psi[1] * q
    A, yc, Ic, yt = props_T(s_eixo, hf, bw, h)
    h_eq = (12 * Ic / s_eixo) ** (1 / 3)
    E = c.Ecs
    d = h - cobrimento - 0.0063 - 0.006
    passos = [Step("Mesa hf", "≥ máx(4 cm; livre/15)", hf * 100, f"cm (livre = {livre * 100:.0f} cm)", "13.2.4.2 — CONFERIR"),
              Step("Nervura bw", "≥ 5 cm", bw * 100, "cm", "13.2.4.2 — CONFERIR"),
              Step("Espaçamento entre eixos", classe, s_eixo * 100, "cm", "14.7.7 — CONFERIR"),
              Step("Volume de concreto", "por m² de laje", vol, "m³/m²", ""),
              Step("Peso próprio", "25·vol + enchimento", pp, "kN/m²", ""),
              Step("Carga total (serviço) / cálculo", "pp + rev + q; ×1,4", w_k, f"/ {w_d:.2f} kN/m²", ""),
              Step("Espessura equivalente", "(12·I_nervura/s)^(1/3)", h_eq * 100, "cm", "mesma rigidez à flexão")]
    if tipo == "bi":
        from ..fem.mesh import rectangle
        from ..fem.plate import PlateModel, assert_plate, wood_armer
        L = min(lx, ly)
        ny = max(8, round(n * ly / lx))
        res = {}
        for nome, w in (("d", w_d), ("qp", w_qp), ("fr", w_fr)):
            pm = PlateModel(rectangle(lx, ly, n, ny), E, 0.2, h_eq)
            pm.rectangular_edges(*bordas)
            pm.pressure(w)
            r = pm.solve()
            assert_plate(r)
            res[nome] = (pm, r)
        pm, r = res["d"]
        nd = r.nodal()
        wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])
        m_pos = max(float(wa["mx_inf"].max()), float(wa["my_inf"].max()))
        X, Y = pm.mesh.nodes.T
        m_neg = 0.0                                   # só nas bordas engastadas (nos cantos apoiados é armadura de canto)
        for tb, sel, nv in zip(bordas, (np.isclose(X, 0), np.isclose(X, lx), np.isclose(Y, 0), np.isclose(Y, ly)),
                               ((-1, 0), (1, 0), (0, -1), (0, 1))):
            if tb == "engastada":
                m_neg = min(m_neg, float(np.min(r.edge_distribution(np.flatnonzero(sel), nv)["m"][1:-1])))
        V = 0.0
        for sel, nv in ((np.isclose(X, 0), (-1, 0)), (np.isclose(X, lx), (1, 0)), (np.isclose(Y, 0), (0, -1)), (np.isclose(Y, ly), (0, 1))):
            idx = np.flatnonzero(sel)
            try:
                V = max(V, float(np.max(np.abs(r.edge_distribution(idx, nv)["r"]))))
            except Exception:
                pass
        a_el = float(res["qp"][1].deflection.max())
        rq = res["qp"][1].nodal(); rf = res["fr"][1].nodal()
        Ma_qp = max(float(rq["mx"].max()), float(rq["my"].max())) * s_eixo
        Ma_fr = max(float(rf["mx"].max()), float(rf["my"].max())) * s_eixo
        Md_pos, Md_neg, Vd = m_pos * s_eixo, abs(m_neg) * s_eixo, V * s_eixo
        a_el_rib = a_el
        passos.append(Step("Análise", "placa MEF (MITC4), espessura equivalente", lx, f"× {ly:.2f} m", "elementos finitos"))
    else:
        L = lx
        key = tuple(sorted((bordas[0], bordas[1]), key=lambda b: b != "engastada"))
        if key not in _UNI:
            raise ValueError("Laje unidirecional: apoios 'apoiada' ou 'engastada' nas duas pontas.")
        cp, cn, cv, ca = _UNI[key]
        wr = lambda w: w * s_eixo
        Md_pos, Md_neg, Vd = cp * wr(w_d) * L**2, cn * wr(w_d) * L**2, cv * wr(w_d) * L
        Ma_qp, Ma_fr = cp * wr(w_qp) * L**2, cp * wr(w_fr) * L**2
        a_el_rib = ca * wr(w_qp) * L**4 / (E * Ic)
        passos.append(Step("Análise", f"nervura biapoiada/engastada ({key[0]}–{key[1]})", L, "m", "fórmulas fechadas"))
    bf = min(s_eixo, bw + 0.2 * L)                               # 14.6.2.2: b1 ≤ 0,1·a (a ≈ L) — CONFERIR
    fp = flexao_retangular(Md_pos, bw, h, d, c, s, bf=bf, hf=hf)
    As_p = fp["As"]
    neg = flexao_retangular(Md_neg, bw, h, d, c, s) if Md_neg > 0 else None
    ok_neg = neg is None or (neg["As2"] == 0 and neg["x_d"] <= c.xd_lim + 1e-9)
    if s_eixo <= 0.65 + 1e-9:
        vr = vrd1_laje(d, As_p, c, bw=bw)
        ok_v = Vd <= vr
        cort = {"criterio": "laje (VRd1, sem estribos)", "VRd": vr}
    else:
        ct = cortante_modelo1(Vd, bw, d, c, s)
        ok_v = ct["ok"]
        cort = {"criterio": "viga (modelo I, estribos)", "VRd": ct.get("VRd2", float("nan"))}
    fl = flecha_T(a_el_rib, Ma_qp, bf, hf, bw, h, d, As_p, c, s, L)
    mesa = None
    if s_eixo > 0.65 + 1e-9:
        m_mesa = w_d * livre**2 / 12                              # mesa engastada nas nervuras
        mesa = {"Md": m_mesa}
        passos.append(Step("Flexão da mesa", "w_d·livre²/12 (por m)", m_mesa, "kN·m/m", "14.7.7"))
    passos += [Step("Md positivo por nervura", "seção T, bf = mín(s; bw + 0,2·L)", Md_pos, f"kN·m (bf = {bf * 100:.0f} cm)", "14.6.2.2"),
               Step("As positiva por nervura", "flexão seção T", As_p * 1e4, f"cm² → {_barras(As_p)}", "17.3")]
    if neg:
        passos.append(Step("Md negativo por nervura", "seção bw × h (sem mesa comprimida)", Md_neg,
                           f"kN·m → As {neg['As'] * 1e4:.2f} cm² por nervura" + ("" if ok_neg else " — maciçar junto ao apoio"), "17.3"))
    passos += [Step("Vd por nervura", cort["criterio"], Vd, f"kN (VRd = {cort['VRd']:.1f})", "19.4 / 17.4")]
    ok = ok_geo and fp["ok"] and ok_neg and ok_v and fl["ok"]
    return {"ok": bool(ok), "ok_geo": bool(ok_geo), "classe": classe, "pp": pp, "h_eq": h_eq, "Md_pos": Md_pos,
            "Md_neg": Md_neg, "Vd": Vd, "As_pos": As_p * 1e4, "barras_pos": _barras(As_p),
            "As_neg": (neg["As"] * 1e4 if neg else 0.0), "macicar": not ok_neg, "ok_v": bool(ok_v), "cort": cort,
            "flecha": fl, "mesa": mesa, "bf": bf, "consumo": vol, "passos": passos + fl["passos"]}


# ====================================================================== faixa protendida
CORDOALHAS = {"12,7": (0.987e-4, 1900e3, 1710e3), "15,2": (1.40e-4, 1900e3, 1710e3)}   # Ap (m²), fptk, fpyk (kPa)


def faixa_protendida(vaos: list, h: float, c: Concrete, s: Steel, g_rev: float = 1.0, q: float = 2.0,
                     cordoalha: str = "12,7", perdas: float = 0.15, k_bal: float = 0.8, cob_cabo: float = 0.035,
                     uso: str = "residencial", phi_fluencia: float = 2.0, b: float = 1.0) -> dict:
    """Faixa de laje (largura b, padrão 1 m) contínua sobre apoios simples, protendida com cordoalha engraxada.

    Cabo parabólico: no centroide nas extremidades, alto nos apoios internos, baixo no meio dos vãos.
    P∞ = Ap·σpi·(1 − perdas), σpi = mín(0,80·fptk; 0,88·fpyk) — CONFERIR 9.6.1.2.1 (não aderente).
    Força escolhida para equilibrar k_bal da carga permanente no vão crítico.
    """
    Ap1, fptk, fpyk = CORDOALHAS[cordoalha]
    psi = PSI[uso]
    sigpi = min(0.80 * fptk, 0.88 * fpyk)
    P1 = Ap1 * sigpi * (1 - perdas)
    g = GAMMA_C * h + g_rev
    e_max = h / 2 - cob_cabo - 0.0075
    nv = len(vaos)
    # flechas do cabo por vão: centro baixo (e_max abaixo do centroide); apoios internos altos (e_max acima)
    sag = []
    for i, L in enumerate(vaos):
        e_esq = e_max if i > 0 else 0.0
        e_dir = e_max if i < nv - 1 else 0.0
        sag.append(e_max + (e_esq + e_dir) / 2)
    P_req = max(k_bal * g * b * L**2 / (8 * f) for L, f in zip(vaos, sag))
    n_cord = P_req / P1
    esp = math.floor(b / n_cord * 100 / 5) * 5 / 100 if n_cord > 0 else b
    esp = max(esp, 0.10)
    n_real = b / esp
    P = n_real * P1
    Ap = n_real * Ap1
    wb = [8 * P * f / L**2 for L, f in zip(vaos, sag)]
    # análise: G, Q, B (cargas de balanceamento, para cima)
    xs = np.concatenate([[0.0], np.cumsum(vaos)])
    Ecs = c.Ecs
    A, W, I = b * h, b * h**2 / 6, b * h**3 / 12
    nd = 10

    def modelo(case):
        m = Model("faixa protendida")
        pts = []
        for i, L in enumerate(vaos):
            pts += list(np.linspace(xs[i], xs[i + 1], nd + 1)[:-1])
        pts.append(xs[-1])
        for k, x in enumerate(pts):
            m.node(f"N{k}", float(x), 0.0)
        mat, sec = Material("C", Ecs), Section.rectangle(b, h)
        for k in range(len(pts) - 1):
            e = f"E{k}"
            m.element(e, f"N{k}", f"N{k+1}", mat, sec)
            vao = int(np.searchsorted(xs, (pts[k] + pts[k + 1]) / 2) - 1)
            w = {"G": -g * b, "Q": -q * b, "B": wb[vao]}[case]
            m.load_element(e, qy=w, system="global")
        apo = [k for k, x in enumerate(pts) if np.isclose(x, xs).any()]
        m.pinned(f"N{apo[0]}")
        for k in apo[1:]:
            m.roller(f"N{k}")
        return m, pts, apo

    R, pts = {}, None
    for cs in ("G", "Q", "B"):
        m, pts, apo = modelo(cs)
        R[cs] = solve(m)
    ne = len(pts) - 1
    xm = np.array([(pts[k] + pts[k + 1]) / 2 for k in range(ne)])
    xv = np.array(pts)

    def Mx(cs):            # momento nos nós
        r = R[cs]
        out = [float(r.elements["E0"].M(0.0))]
        for k in range(ne):
            out.append(float(r.elements[f"E{k}"].M(pts[k + 1] - pts[k])))
        return np.array(out)

    MG, MQ, MB = Mx("G"), Mx("Q"), Mx("B")
    # excentricidade do cabo em cada nó (positivo = abaixo do centroide) e momento primário P·e
    def ecc(x):
        i = min(int(np.searchsorted(xs, x, side="right") - 1), nv - 1)
        L, t = vaos[i], (x - xs[i]) / vaos[i]
        e_esq = -e_max if i > 0 else 0.0
        e_dir = -e_max if i < nv - 1 else 0.0
        return (1 - t) * e_esq + t * e_dir + 4 * sag[i] * t * (1 - t)
    e = np.array([ecc(x) for x in xv])
    M1 = -P * e          # convenção do motor: M > 0 traciona embaixo; cabo abaixo comprime embaixo → M primário < 0
    Mhip = MB - M1
    # serviço: tensões (compressão negativa), quase permanente e frequente
    def tens(M):
        return -P / A - M / W, -P / A + M / W          # topo, base (M > 0 traciona a base)
    Mqp, Mfr = MG + psi[2] * MQ + MB, MG + psi[1] * MQ + MB
    st_qp, sb_qp = tens(Mqp)
    st_fr, sb_fr = tens(Mfr)
    fct = c.fctk_inf_MPa * 1e3
    tr_max = float(max(st_fr.max(), sb_fr.max()))
    comp_max = float(-min(st_qp.min(), sb_qp.min()))
    # ELU
    base = 1.4 * (MG + MQ)
    Md_pos = float(max((base + gp * Mhip).max() for gp in (0.9, 1.2)))
    Md_neg = float(max(-(base + gp * Mhip).min() for gp in (0.9, 1.2)))
    dp = h / 2 + e_max
    rho_p = Ap / (b * dp)
    Lh = max(vaos) / h
    dsp = min(70e3 + c.fck * 1e3 / (100 * rho_p), 420e3) if Lh <= 35 else min(70e3 + c.fck * 1e3 / (300 * rho_p), 210e3)
    sig_p = min(P / Ap + dsp, fpyk) / 1.15
    sig, lam = c.sigma_rect, c.lam
    d = h - 0.03

    def As_pass(Md, dpp):
        As = 0.0
        for _ in range(200):
            x = (Ap * sig_p + As * s.fyd) / (sig * b * lam)
            Mr = Ap * sig_p * (dpp - lam * x / 2) + As * s.fyd * (d - lam * x / 2)
            if Mr >= Md:
                return As, x
            As += 0.05e-4
        return As, x
    As_pos, x_pos = As_pass(Md_pos, dp)
    As_neg, x_neg = As_pass(Md_neg, dp) if nv > 1 else (0.0, 0.0)
    rho_min = 0.0015
    As_min = max(rho_min - 0.5 * Ap / (b * h), 0.5 * rho_min) * b * h                    # 19.3.3.2 — CONFERIR
    As_pos = max(As_pos, As_min)
    if nv > 1:
        As_neg = max(As_neg, As_min)
    # flecha de longo prazo com a carga líquida (g + ψ2·q − w_b), seção bruta
    a_el = 0.0
    for k in range(len(pts)):
        dG = R["G"].displacement(f"N{k}")[1]; dQ = R["Q"].displacement(f"N{k}")[1]; dB = R["B"].displacement(f"N{k}")[1]
        a_el = max(a_el, abs(dG + psi[2] * dQ + dB))
    a_tot = a_el * (1 + phi_fluencia)
    lim = max(vaos) / 250
    Pm = P / A
    passos = [Step("σpi", "mín(0,80·fptk; 0,88·fpyk)", sigpi / 1e3, "MPa", "9.6.1.2.1 — CONFERIR"),
              Step("P∞ por cordoalha", f"Ap·σpi·(1 − {perdas:.0%} de perdas)", P1, "kN", "perdas estimadas — CONFERIR"),
              Step("Carga permanente g", "25·h + revestimento", g, "kN/m²", ""),
              Step("Flecha do cabo (vão crítico)", "e no meio + média dos apoios", max(sag), "m", ""),
              Step("Cordoalhas por metro", f"equilibrar {k_bal:.0%} de g: P = k·g·L²/(8f)", n_real, f"→ 1 a cada {esp * 100:.0f} cm", "balanceamento de cargas"),
              Step("Pré-compressão média P/A", "0,8 a 3,5 MPa usual", Pm / 1e3, "MPa", "PTI / literatura — CONFERIR"),
              Step("Carga equilibrada w_b (vão crítico)", "8·P·f/L²", max(wb), f"kN/m (g = {g:.2f})", ""),
              Step("Momento hiperestático máx.", "M_b − P·e", float(np.abs(Mhip).max()), "kN·m/m", ""),
              Step("Tração máx. (frequente)", "−P/A ± M/W", tr_max / 1e3, f"MPa (fctk,inf = {fct / 1e3:.2f})", "13.4 — CONFERIR critério"),
              Step("Compressão máx. (quase permanente)", "−P/A ± M/W", comp_max / 1e3, f"MPa (0,6·fck = {0.6 * c.fck:.1f})", "CONFERIR"),
              Step("Δσp (cabo não aderente)", "70 + fck/(100ρp) ≤ 420 (L/h ≤ 35) ou 70 + fck/(300ρp) ≤ 210", dsp / 1e3, "MPa", "17.2.4 — CONFERIR"),
              Step("Md positivo / negativo", "1,4(G + Q) + γp·M_hip", Md_pos, f"/ {Md_neg:.1f} kN·m/m", "γp = 1,2 / 0,9 — CONFERIR"),
              Step("As passiva positiva", "complemento para MRd ≥ Md; mín. 19.3.3.2", As_pos * 1e4, "cm²/m", "CONFERIR mínimos"),
              Step("As passiva negativa (apoios)", "complemento para MRd ≥ Md; mín. 19.3.3.2", As_neg * 1e4, "cm²/m",
                   "em laje lisa sobre pilares, conferir também As ≥ 0,00075·h·ℓ na faixa do pilar — CONFERIR"),
              Step("Flecha total (carga líquida)", f"a_el·(1 + φ), φ = {phi_fluencia:g}", a_tot * 1e3, f"mm (L/250 = {lim * 1e3:.1f})", "13.3")]
    ok = tr_max <= fct and comp_max <= 0.6 * c.fck * 1e3 and a_tot <= lim and 0.8e3 <= Pm <= 3.5e3
    return {"ok": bool(ok), "n_por_m": n_real, "esp": esp, "P": P, "Pm": Pm / 1e3, "wb": wb, "g": g, "sag": sag,
            "e_max": e_max, "tr_max": tr_max / 1e3, "comp_max": comp_max / 1e3, "fct": fct / 1e3, "dsp": dsp / 1e3,
            "Md_pos": Md_pos, "Md_neg": Md_neg, "As_pos": As_pos * 1e4, "As_neg": As_neg * 1e4, "flecha": a_tot * 1e3,
            "flecha_lim": lim * 1e3, "x": xv.tolist(), "e": e.tolist(), "MG": MG.tolist(), "MB": MB.tolist(),
            "Mhip": Mhip.tolist(), "M1": M1.tolist(), "xs_apoios": xs.tolist(), "passos": passos}
