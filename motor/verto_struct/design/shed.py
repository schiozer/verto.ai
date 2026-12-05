"""Galpão em aço — pórtico plano de alma cheia (colunas + vigas inclinadas em duas águas), NBR 8800:2024.

Análise (motor, 2ª ordem P-Δ) conforme o método de análise com imperfeições (NBR 8800, 4.9.7 — CONFERIR):
  - forças nocionais horizontais = 0,3 % das cargas gravitacionais de cálculo, no topo das colunas;
  - rigidez reduzida a 80 % (E·0,8) para as imperfeições de material;
  - com isso, comprimento de flambagem no plano K·L = L da barra.
Ações (por m² de cobertura/fachada, × espaçamento entre pórticos):
  G: telhas + terças + contraventamentos (entrada) + peso próprio do pórtico;
  Q: sobrecarga de cobertura (padrão 0,25 kN/m² em projeção horizontal — NBR 8800 Anexo B, CONFERIR);
  W: vento NBR 6123:2023 — q no topo (cumeeira); coeficientes de pressão externa por face são ENTRADAS (tabelas 4 e 5
     da norma dependem da geometria), cpi = +0,2 ou −0,3 (duas faces opostas permeáveis — CONFERIR).
Combinações (NBR 8800 4.7.7 — CONFERIR): γg = 1,25 (1,0 favorável), γq = 1,5, γw = 1,4; ψ0: Q 0,5; W 0,6.
Verificações: tração/compressão/flexão/interação pelo módulo steel (perfis I não esbeltos); deslocamentos
(Anexo C — CONFERIR): viga L/250 (G + Q), topo da coluna H/300 (vento).
"""
from __future__ import annotations

import math

import numpy as np

from ..model import Material, Model, Section
from ..solver import solve
from . import steel as st
from .materials import Step
from .wind import fator_s2, classe, S3

GAMMA_S = 78.5      # kN/m³


def _secao(s: st.ISection) -> Section:
    return Section(s.name, s.A * 1e-6, s.Ix * 1e-12, s.d * 1e-3)


def galpao(L: float, H: float, inclinacao: float, espac: float, col: st.ISection, vig: st.ISection,
           aco: st.SteelGrade | None = None, base: str = "rotulada", g_cob: float = 0.20, q_cob: float = 0.25,
           g_fech: float = 0.10, V0: float = 40.0, S1: float = 1.0, categoria: int = 3, grupo_s3: int = 3,
           comprimento: float = 40.0, cpe90: tuple = (0.7, -0.5, -0.9, -0.5), cpe0: tuple = (-0.8, -0.8),
           cpi: tuple = (0.2, -0.3), Ly_col: float | None = None, Lb_viga: float = 2.5, n_div: int = 12) -> dict:
    """L: vão (m); H: altura das colunas (m); inclinacao: em % (ex.: 10 = 10 %); espac: entre pórticos (m).

    cpe90 (vento perpendicular à cumeeira): (parede barlavento, parede sotavento, água barlavento, água sotavento);
    cpe0 (vento paralelo à cumeeira): (paredes laterais, telhado). Positivo = pressão (empurra a superfície).
    Ly_col: travamento fora do plano das colunas (padrão H); Lb_viga: distância entre travamentos da mesa inferior
    da viga (mãos-francesas) — vale para mesa comprimida na sucção e, conservadoramente, também na gravidade."""
    aco = aco or st.SteelGrade()
    th = math.atan(inclinacao / 100)
    f = L / 2 * math.tan(th)
    Lr = (L / 2) / math.cos(th)
    Ly_col = H if Ly_col is None else Ly_col
    E = st.E_ACO * 1e3 * 0.8                         # kN/m², rigidez reduzida (4.9.7)
    sc, sv = _secao(col), _secao(vig)
    pp_c, pp_v = GAMMA_S * col.A * 1e-6, GAMMA_S * vig.A * 1e-6
    # vento: pressão dinâmica no topo (cumeeira)
    z = H + f
    cls = classe(max(L, comprimento, z))
    Vk = V0 * S1 * fator_s2(z, categoria, cls) * S3[grupo_s3]
    qw = 0.613 * Vk**2 / 1e3
    # cargas por metro de barra (por pórtico)
    gv = g_cob * espac + pp_v                         # na viga, por comprimento inclinado
    qv = q_cob * espac * math.cos(th)                 # sobrecarga em projeção → por comprimento inclinado
    nos = {"A": (0.0, 0.0), "B": (0.0, H), "C": (L / 2, H + f), "D": (L, H), "E": (L, 0.0)}

    def modelo(E=E):
        m = Model("pórtico de galpão")
        pts = {}
        for nome, (a, b) in nos.items():
            m.node(nome, a, b)
        mat = Material("aço (0,8E)", E)
        barras = {"col_esq": ("A", "B", sc), "viga_esq": ("B", "C", sv), "viga_dir": ("C", "D", sv), "col_dir": ("E", "D", sc)}
        for bid, (i, j, sec) in barras.items():
            xi, yi = nos[i]; xj, yj = nos[j]
            ids = [i] + [f"{bid}_{k}" for k in range(1, n_div)] + [j]
            for k in range(1, n_div):
                m.node(f"{bid}_{k}", xi + (xj - xi) * k / n_div, yi + (yj - yi) * k / n_div)
            for k in range(n_div):
                m.element(f"{bid}#{k}", ids[k], ids[k + 1], mat, sec)
            pts[bid] = ids
        for n_ in ("A", "E"):
            m.fixed(n_) if base == "engastada" else m.pinned(n_)
        # G e Q
        for bid in ("viga_esq", "viga_dir"):
            for k in range(n_div):
                m.load_element(f"{bid}#{k}", qy=-gv, system="global", case="G")
                m.load_element(f"{bid}#{k}", qy=-qv, system="global", case="Q")
        for bid in ("col_esq", "col_dir"):
            for k in range(n_div):
                m.load_element(f"{bid}#{k}", qy=-(pp_c + g_fech * espac), system="global", case="G")
        # vento: pressão p = (cpe − cpi)·qw·espac, normal à superfície (positivo empurra para dentro do galpão)
        for ci, cpi_ in enumerate(cpi):
            c90 = [(cpe90[0] - cpi_), (cpe90[1] - cpi_), (cpe90[2] - cpi_), (cpe90[3] - cpi_)]
            c0 = [(cpe0[0] - cpi_), (cpe0[0] - cpi_), (cpe0[1] - cpi_), (cpe0[1] - cpi_)]
            for nome_caso, cc in ((f"W90_{ci}", c90), (f"W0_{ci}", c0)):
                _vento(m, n_div, [c * qw * espac for c in cc], th, nome_caso)
        # forças nocionais (0,3 % da gravidade de cálculo) — aplicadas como caso unitário N (por kN de gravidade)
        m.load_node("B", Fx=0.5, case="N")
        m.load_node("D", Fx=0.5, case="N")
        return m, pts

    m, pts = modelo()
    G_tot = 2 * gv * Lr + 2 * (pp_c + g_fech * espac) * H
    Q_tot = 2 * qv * Lr
    casos_w = [f"W90_{i}" for i in range(len(cpi))] + [f"W0_{i}" for i in range(len(cpi))]
    combos = {"1,25G + 1,5Q": {"G": 1.25, "Q": 1.5}}
    for w in casos_w:
        combos[f"1,25G + 1,4{w} + 1,5·0,5Q"] = {"G": 1.25, w: 1.4, "Q": 0.75}
        combos[f"1,25G + 1,5Q + 1,4·0,6{w}"] = {"G": 1.25, "Q": 1.5, w: 0.84}
        combos[f"1,0G + 1,4{w}"] = {"G": 1.0, w: 1.4}
    for nome, fac in combos.items():           # notional: 0,3 % da gravidade de cálculo da combinação
        grav = fac.get("G", 0) * G_tot + fac.get("Q", 0) * Q_tot
        fac["N"] = 0.003 * grav
    # análise de 2ª ordem por combinação (não linear geométrica: não superpõe)
    res = {nome: solve(m, factors=fac, second_order=True) for nome, fac in combos.items()}

    def esforcos(r, bid):
        out = []
        for k in range(n_div):
            e = r.elements[f"{bid}#{k}"]
            for t in (0.0, e.L):
                out.append((float(e.N(t)), float(e.M(t)), float(e.V(t))))
        return out

    # verificação das barras
    ver = {}
    for grupo, bids, sec, KyLy, Lb in (("coluna", ("col_esq", "col_dir"), col, Ly_col, Ly_col),
                                        ("viga", ("viga_esq", "viga_dir"), vig, Lb_viga, Lb_viga)):
        Lbarra = H if grupo == "coluna" else Lr
        try:
            comp = st.compressao(sec, aco, Lbarra, KyLy, area_efetiva=True)
        except st.SlenderSectionError as ex:
            ver[grupo] = {"erro": str(ex)}
            continue
        tr = st.tracao(sec, aco)
        fx = st.flexao_x(sec, aco, Lb)
        cv = st.cortante_alma(sec, aco)
        pior = (0.0, None)
        for nome, r in res.items():
            for bid in bids:
                for N, M, V in esforcos(r, bid):
                    NRd = comp["Nc_Rd"] if N < 0 else tr["Nt_Rd"]
                    it = st.interacao(abs(N), NRd, abs(M), fx["MRd"])
                    u = max(it["util"], abs(V) / cv["VRd"])
                    if u > pior[0]:
                        pior = (u, (nome, N, M, V))
        u, (cn, N, M, V) = pior
        ver[grupo] = {"perfil": sec.name, "util": u, "combo": cn, "N": N, "M": M, "V": V, "NcRd": comp["Nc_Rd"],
                      "NtRd": tr["Nt_Rd"], "MRd": fx["MRd"], "VRd": cv["VRd"], "governa_M": fx.get("governa", ""),
                      "passos": comp["passos"] + fx["passos"] + cv["passos"]}
    # deslocamentos em serviço (rigidez integral E, 1ª ordem)
    m_els, _ = modelo(st.E_ACO * 1e3)
    rGQ = solve(m_els, factors={"G": 1.0, "Q": 1.0})
    flecha_v = abs(rGQ.displacement("C")[1])
    desl_h = max(abs(solve(m_els, factors={w: 1.0}).displacement(n_)[0]) for w in casos_w for n_ in ("B", "D"))
    lim_v, lim_h = L / 250, H / 300
    # reações na base (cálculo): máximas compressão, arrancamento e horizontal
    reac = {"V_max": 0.0, "V_min": 0.0, "H_max": 0.0, "M_max": 0.0}
    for r in res.values():
        for n_ in ("A", "E"):
            R = r.reaction(n_)
            reac["V_max"] = max(reac["V_max"], float(R[1])); reac["V_min"] = min(reac["V_min"], float(R[1]))
            reac["H_max"] = max(reac["H_max"], abs(float(R[0]))); reac["M_max"] = max(reac["M_max"], abs(float(R[2])))
    peso = (2 * col.A * H + 2 * vig.A * Lr) * 1e-6 * GAMMA_S / 9.81 * 1e3 / (L * espac) * 1.15   # kg/m², +15 % ligações
    ok = all("util" in v and v["util"] <= 1.0 for v in ver.values()) and flecha_v <= lim_v and desl_h <= lim_h
    passos = [Step("Inclinação / flecha da cobertura", "atan(i)", math.degrees(th), f"° / f = {f:.2f} m", ""),
              Step("Vento: Vk e q no topo", "V0·S1·S2·S3; 0,613·Vk²", Vk, f"m/s → q = {qw:.3f} kN/m²", "NBR 6123:2023"),
              Step("Coeficientes (vento 90°)", "cpe barlav./sotav./água barlav./água sotav.", cpe90[0], f"/ {cpe90[1]} / {cpe90[2]} / {cpe90[3]}", "tabelas 4 e 5 — ENTRADA, CONFERIR"),
              Step("cpi", "duas faces opostas permeáveis", cpi[0], f"/ {cpi[1]}", "NBR 6123 — CONFERIR"),
              Step("Carga permanente na viga", "g·espaçamento + peso do perfil", gv, "kN/m", ""),
              Step("Sobrecarga na viga", "q·espaçamento·cos θ", qv, "kN/m", "NBR 8800 Anexo B — CONFERIR"),
              Step("Forças nocionais", "0,3 % da gravidade de cálculo", 0.003 * (1.25 * G_tot + 1.5 * Q_tot), "kN (comb. 1)", "4.9.7 — CONFERIR"),
              Step("Análise", "2ª ordem (P-Δ), rigidez 0,8·EI, K = 1", 0.0, "", "4.9.7"),
              Step("Coluna: utilização máx.", ver.get("coluna", {}).get("combo", "—"), ver.get("coluna", {}).get("util", float("nan")), "", "5.5.1.2"),
              Step("Viga: utilização máx.", ver.get("viga", {}).get("combo", "—"), ver.get("viga", {}).get("util", float("nan")), "", "5.5.1.2"),
              Step("Flecha da viga (G + Q)", "cumeeira", flecha_v * 1e3, f"mm (L/250 = {lim_v * 1e3:.0f})", "Anexo C — CONFERIR"),
              Step("Deslocamento do topo da coluna (vento)", "máx. entre casos", desl_h * 1e3, f"mm (H/300 = {lim_h * 1e3:.0f})", "Anexo C — CONFERIR"),
              Step("Reações na base (cálculo)", "V máx. / V mín. (arrancamento) / H máx.", reac["V_max"], f"/ {reac['V_min']:.1f} / {reac['H_max']:.1f} kN", ""),
              Step("Taxa de aço do pórtico", "colunas + vigas, +15 % ligações", peso, "kg/m²", "estimativa")]
    return {"ok": bool(ok), "ver": ver, "flecha_v": flecha_v * 1e3, "lim_v": lim_v * 1e3, "desl_h": desl_h * 1e3,
            "lim_h": lim_h * 1e3, "reac": reac, "peso_kg_m2": peso, "qw": qw, "Vk": Vk, "f": f, "theta": math.degrees(th),
            "combos": list(combos), "G_tot": G_tot, "Q_tot": Q_tot, "res": res, "pts": pts, "modelo": m, "passos": passos}


def _vento(m, n_div, p, th, caso):
    """Aplica pressões normais (kN/m) nas 4 barras. p = [parede esq., parede dir., água esq., água dir.],
    positivo = pressão sobre a face externa (empurra para dentro do galpão)."""
    # parede esquerda (x = 0): pressão para +x; parede direita (x = L): pressão para −x
    _glob(m, "col_esq", n_div, (p[0], 0.0), caso)
    _glob(m, "col_dir", n_div, (-p[1], 0.0), caso)
    # águas: normal externa da água esquerda = (−sen θ, cos θ); pressão empurra para dentro = −p·normal
    s, c = math.sin(th), math.cos(th)
    _glob(m, "viga_esq", n_div, (p[2] * s, -p[2] * c), caso)
    _glob(m, "viga_dir", n_div, (-p[3] * s, -p[3] * c), caso)


def _glob(m, bid, n_div, q, caso):
    for k in range(n_div):
        m.load_element(f"{bid}#{k}", qx=q[0], qy=q[1], system="global", case=caso)
