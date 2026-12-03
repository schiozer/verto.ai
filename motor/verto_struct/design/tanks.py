"""Reservatório retangular de concreto armado (caixa d'água) — paredes, fundo e tampa por placas MEF (MITC4).

Hipóteses (prática de projeto; CONFERIR com o engenheiro):
  - paredes: placas com bordas verticais engastadas (continuidade nos cantos), base engastada no fundo e topo
    apoiado na tampa (ou livre sem tampa); pressão hidrostática γw·(Hágua − y);
  - fundo: placa com bordas engastadas nas paredes, carga γw·Hágua + peso próprio; tampa: bordas apoiadas;
  - tração direta nas paredes = reação da parede adjacente no canto; flexo-tração simplificada:
    As(face) = As,flexão + Nd/(2·fyd);
  - estanqueidade: abertura de fissuras na combinação de serviço com água cheia (ψ = 1), limite wk de ENTRADA
    (0,1–0,2 mm usuais em reservatórios — a NBR 6118 não fixa; CONFERIR); a armadura é aumentada até atender.
Faces: em cada placa, "externa" = lado oposto à água (momento positivo da placa), "interna" = lado da água.
"""
from __future__ import annotations

import math

import numpy as np

from ..fem.mesh import rectangle
from ..fem.plate import PlateModel, assert_plate, wood_armer
from .beam import fissuracao
from .materials import Concrete, Step, Steel, bar_area
from .slab import armadura_laje

GAMMA_W, GAMMA_C = 10.0, 25.0
_PHIS = (6.3, 8.0, 10.0, 12.5, 16.0)


def _placa(L, H, h, E, bordas, carga, n=12):
    """Placa L (x) × H (y); carga(x, y) [kN/m²] avaliada no centróide de cada elemento."""
    ny = max(4, round(n * H / L))
    p = PlateModel(rectangle(L, H, n, ny), E, 0.2, h)
    p.rectangular_edges(*bordas)
    nodes, elems = p.mesh.nodes, p.mesh.elems
    for e in range(len(elems)):
        xc, yc = nodes[elems[e]].mean(axis=0)
        v = carga(xc, yc)
        if v:
            p.pressure(v, [e])
    r = p.solve()
    assert_plate(r)
    return p, r


def _arranjo(As_req, h):
    smax = min(2 * h, 0.20)
    for phi in _PHIS:
        sp = math.floor(bar_area(phi) / As_req * 100) / 100
        if sp >= 0.10:
            sp = min(sp, smax)
            return phi, sp, bar_area(phi) / sp
    return 16.0, 0.10, bar_area(16.0) / 0.10


def _face(Md, Mk, Nd, h, d, c, s, wk_lim, cob):
    """Armadura de uma face (por m): flexão + tração direta; aumenta até wk ≤ limite."""
    arm = armadura_laje(abs(Md), h, d, c, s, "negativa")
    As = arm["As_cm2_m"] / 1e4 + max(Nd, 0.0) / (2 * s.fyd)
    phi, sp, As_ef = _arranjo(As, h)
    wk, aumentou = 0.0, False
    for _ in range(40):
        if abs(Mk) < 1e-6:
            break
        wk = fissuracao(abs(Mk), 1.0, h, d, As_ef, phi, c, s, 2, cob)["wk_mm"]
        if wk <= wk_lim:
            break
        As = As_ef * 1.08
        phi, sp, As_ef = _arranjo(As, h)
        aumentou = True
    return {"As": As_ef * 1e4, "sug": f"φ{phi:g} c/{sp * 100:.0f}", "ok": wk <= wk_lim + 1e-9,
            "wk": float(wk),
            "governa": "fissuração" if aumentou else ("mínima" if arm["As_cm2_m"] <= arm["As_min_cm2_m"] + 1e-9 and Nd <= 0 else "resistência")}


def reservatorio(a: float, b: float, H_agua: float, H: float, hp: float, hf: float, ht: float, c: Concrete,
                 s: Steel, com_tampa: bool = True, q_tampa: float = 1.0, rev_tampa: float = 0.5,
                 gamma_f: float = 1.4, wk_lim: float = 0.2, cobrimento: float = 0.03, n: int = 16) -> dict:
    """Reservatório retangular a × b (vãos internos de cálculo, eixos das paredes) e altura H (m)."""
    if H_agua > H:
        raise ValueError("A lâmina d'água não pode passar a altura da parede.")
    E = c.Ecs_MPa * 1e3
    agua = lambda x, y: GAMMA_W * max(H_agua - y, 0.0)
    topo = "apoiada" if com_tampa else "livre"
    d_p, d_f, d_t = hp - cobrimento - 0.005, hf - cobrimento - 0.005, ht - cobrimento - 0.005
    paredes, memorial = {}, []
    reac_canto = {}
    res_par = {}
    for nome, L in (("A", a), ("B", b)):          # parede A tem comprimento a; parede B tem comprimento b
        p, r = _placa(L, H, hp, E, ("engastada", "engastada", "engastada", topo), agua, n)
        res_par[nome] = (p, r)
        X, Y = p.mesh.nodes.T
        sel = np.flatnonzero(np.isclose(X, 0.0))
        ed = r.edge_distribution(sel, (-1, 0))
        reac_canto[nome] = float(np.max(ed["r"][1:-1]))        # kN/m que a parede puxa da adjacente (serviço)
    for nome, L in (("A", a), ("B", b)):
        p, r = res_par[nome]
        nd = r.nodal()
        wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])
        X, Y = p.mesh.nodes.T
        ed_base = r.edge_distribution(np.flatnonzero(np.isclose(Y, 0.0)), (0, -1))
        ed_canto = r.edge_distribution(np.flatnonzero(np.isclose(X, 0.0)), (-1, 0))
        outra = "B" if nome == "A" else "A"
        Nk = reac_canto[outra]                                   # tração horizontal na parede
        m_base = float(np.min(ed_base["m"][1:-1]))
        m_canto = float(np.min(ed_canto["m"][1:-1]))
        res = {
            "horizontal externa (vão)": _face(gamma_f * wa["mx_inf"].max(), wa["mx_inf"].max(), gamma_f * Nk, hp, d_p, c, s, wk_lim, cobrimento),
            "horizontal interna (cantos)": _face(gamma_f * min(m_canto, wa["mx_sup"].min()), min(m_canto, wa["mx_sup"].min()), gamma_f * Nk, hp, d_p, c, s, wk_lim, cobrimento),
            "vertical externa (vão)": _face(gamma_f * wa["my_inf"].max(), wa["my_inf"].max(), 0.0, hp, d_p - 0.008, c, s, wk_lim, cobrimento),
            "vertical interna (base)": _face(gamma_f * min(m_base, wa["my_sup"].min()), min(m_base, wa["my_sup"].min()), 0.0, hp, d_p - 0.008, c, s, wk_lim, cobrimento),
        }
        paredes[nome] = {"L": L, "Nk": Nk, "m_base": m_base, "m_canto": m_canto, "faces": res,
                         "w_max_mm": float(r.deflection.max() * 1e3)}
        memorial.append({"titulo": f"Parede {nome} ({L:.2f} × {H:.2f} m, h = {hp * 100:.0f} cm)", "status": all(f["ok"] for f in res.values()),
                         "passos": [Step("Pressão na base", "γw·Hágua", GAMMA_W * H_agua, "kN/m²", ""),
                                    Step("Momento de engaste na base (serviço)", "reações nodais MEF", m_base, "kN·m/m", ""),
                                    Step("Momento no canto (serviço)", "reações nodais MEF", m_canto, "kN·m/m", ""),
                                    Step("Tração direta (serviço)", "reação da parede adjacente", Nk, "kN/m", "flexo-tração simplificada — CONFERIR")]
                         + [Step(f"As {k}", f"γf = {gamma_f:g}; wk ≤ {wk_lim:g} mm ({v['governa']})", v["As"], f"cm²/m → {v['sug']}", f"wk = {v['wk']:.2f} mm")
                            for k, v in res.items()]})
    # fundo
    q_f = GAMMA_W * H_agua + GAMMA_C * hf
    pf, rf = _placa(a, b, hf, E, ("engastada",) * 4, lambda x, y: q_f, n)
    ndf = rf.nodal()
    waf = wood_armer(ndf["mx"], ndf["my"], ndf["mxy"])
    Xf, Yf = pf.mesh.nodes.T
    m_ef = min(float(np.min(rf.edge_distribution(np.flatnonzero(np.isclose(Xf, 0)), (-1, 0))["m"][1:-1])),
               float(np.min(rf.edge_distribution(np.flatnonzero(np.isclose(Yf, 0)), (0, -1))["m"][1:-1])))
    fundo = {"q": q_f, "faces": {
        "inferior x (vão)": _face(gamma_f * waf["mx_inf"].max(), waf["mx_inf"].max(), 0.0, hf, d_f, c, s, wk_lim, cobrimento),
        "inferior y (vão)": _face(gamma_f * waf["my_inf"].max(), waf["my_inf"].max(), 0.0, hf, d_f - 0.008, c, s, wk_lim, cobrimento),
        "superior (bordas)": _face(gamma_f * m_ef, m_ef, 0.0, hf, d_f, c, s, wk_lim, cobrimento)}}
    memorial.append({"titulo": f"Fundo ({a:.2f} × {b:.2f} m, h = {hf * 100:.0f} cm)", "status": all(f["ok"] for f in fundo["faces"].values()),
                     "passos": [Step("Carga no fundo", "γw·Hágua + 25·h", q_f, "kN/m²", "")]
                     + [Step(f"As {k}", f"wk ≤ {wk_lim:g} mm ({v['governa']})", v["As"], f"cm²/m → {v['sug']}", f"wk = {v['wk']:.2f} mm")
                        for k, v in fundo["faces"].items()]})
    tampa = None
    if com_tampa:
        q_t = GAMMA_C * ht + rev_tampa + q_tampa
        pt, rt = _placa(a, b, ht, E, ("apoiada",) * 4, lambda x, y: q_t, n)
        ndt = rt.nodal()
        wat = wood_armer(ndt["mx"], ndt["my"], ndt["mxy"])
        ax = armadura_laje(gamma_f * wat["mx_inf"].max(), ht, d_t, c, s, "positiva_bidirecional")
        ay = armadura_laje(gamma_f * wat["my_inf"].max(), ht, d_t - 0.008, c, s, "positiva_bidirecional")
        tampa = {"q": q_t, "sug_x": ax["sugestao"], "sug_y": ay["sugestao"], "As_x": ax["As_cm2_m"], "As_y": ay["As_cm2_m"]}
        memorial.append({"titulo": f"Tampa ({a:.2f} × {b:.2f} m, h = {ht * 100:.0f} cm)", "status": ax["ok"] and ay["ok"],
                         "passos": [Step("Carga na tampa", "25·h + revestimento + q", q_t, "kN/m²", "q de manutenção — CONFERIR NBR 6120")]
                         + ax["passos"][-3:] + ay["passos"][-3:]})
    vol = a * b * H_agua
    peso_agua = GAMMA_W * vol
    peso_conc = GAMMA_C * (2 * (a + b) * H * hp + a * b * (hf + (ht if com_tampa else 0)))
    ok = all(f["ok"] for P in paredes.values() for f in P["faces"].values()) and all(f["ok"] for f in fundo["faces"].values())
    passos = [Step("Volume útil", "a·b·Hágua", vol, "m³", ""),
              Step("Peso da água", "γw·V", peso_agua, "kN", ""),
              Step("Peso do concreto", "25·volume", peso_conc, "kN", ""),
              Step("Carga total nos apoios (serviço)", "água + concreto + tampa", peso_agua + peso_conc
                   + (a * b * (rev_tampa + q_tampa) if com_tampa else 0), "kN", "")]
    return {"ok": bool(ok), "paredes": paredes, "fundo": fundo, "tampa": tampa, "volume": vol,
            "carga_total": peso_agua + peso_conc + (a * b * (rev_tampa + q_tampa) if com_tampa else 0),
            "passos": passos, "memorial": memorial}
