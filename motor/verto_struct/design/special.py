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
    if a / d < 0.5:
        return consolo_muito_curto(Fd, a, b, h, d, c, s, Hd, c_apoio)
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


MU_ATRITO = {"monolitico": 1.4, "rugosa": 1.0, "lisa": 0.6}


def consolo_muito_curto(Fd: float, a: float, b: float, h: float, d: float, c: Concrete, s: Steel, Hd: float = 0.0,
                        c_apoio: float = 0.15, interface: str = "monolitico") -> dict:
    """Consolo muito curto (a/d ≤ 0,5) pelo modelo de atrito-cisalhamento (NBR 9062:2017 — CONFERIR):
    As,tir = 0,8·Fd/(fyd·μ) + Hd/fyd; costura ≥ 0,5·As,tir; τwd = Fd/(b·d) ≤ τwu = 3,0 + 0,9·ρ·fyd [MPa]
    ≤ 0,27·(1 − fck/250)·fcd ≤ 8 MPa, ρ = As,tir/(b·d); μ = 1,4 (monolítico), 1,0 (junta rugosa), 0,6 (lisa)."""
    mu = MU_ATRITO[interface]
    L = limites_bielas(c)
    As = 0.8 * Fd / (s.fyd * mu) + Hd / s.fyd
    As_cost = 0.5 * As
    rho = As / (b * d)
    fyd = s.fyd / 1e3                                     # MPa
    tau_wd = Fd / (b * d) / 1e3
    tau_wu = min(3.0 + 0.9 * rho * fyd, 0.27 * (1 - c.fck / 250) * c.fcd / 1e3, 8.0)
    s_apoio = Fd / (b * c_apoio)
    ad = a / d
    ok = tau_wd <= tau_wu and s_apoio <= L["fcd3"]
    passos = [Step("a/d", "≤ 0,5: consolo muito curto", ad, "→ atrito-cisalhamento", "NBR 9062:2017 — CONFERIR"),
              Step("μ (interface)", interface, mu, "", "NBR 9062 — CONFERIR"),
              Step("Hd", "entrada (padrão 0,2·Fd)", Hd, "kN", "NBR 9062 — CONFERIR"),
              Step("As do tirante", "0,8·Fd/(fyd·μ) + Hd/fyd", As * 1e4, f"cm² → {_barras(As)}", "NBR 9062 — CONFERIR"),
              Step("Armadura de costura", "≥ 0,5·As,tir", As_cost * 1e4, f"cm² → {_barras(As_cost, (6.3, 8.0, 10.0))}", "NBR 9062 — CONFERIR"),
              Step("τwd", "Fd/(b·d)", tau_wd, "MPa", ""),
              Step("τwu", "3,0 + 0,9·ρ·fyd ≤ 0,27·αv2·fcd ≤ 8 MPa", tau_wu, f"MPa (ρ = {rho * 100:.2f} %)", "NBR 9062 — CONFERIR"),
              Step("σ sob a placa de apoio", "Fd/(b·c)", s_apoio / 1e3, f"MPa (≤ fcd3 = {L['fcd3'] / 1e3:.1f})", "NBR 6118 22.3")]
    return {"ok": bool(ok), "tipo": "muito curto", "a_d": ad, "z": float("nan"), "theta": float("nan"), "T": As * s.fyd,
            "As": As * 1e4, "barras": _barras(As), "As_cost": As_cost * 1e4, "costura": _barras(As_cost, (6.3, 8.0, 10.0)),
            "s_apoio": s_apoio / 1e3, "s_biela": tau_wd, "fcd3": L["fcd3"] / 1e3, "Hd": Hd, "tau_wd": tau_wd,
            "tau_wu": tau_wu, "mu": mu, "passos": passos}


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


def viga_parede_continua(p: float, vaos: list, h: float, b: float, c: Concrete, s: Steel, c_apoio: float = 0.30,
                         carga_inferior: float = 0.0, mef: bool = False) -> dict:
    """Viga-parede contínua com carga uniforme de cálculo p (kN/m, topo) + carga_inferior (kN/m, na base).

    Momentos de viga contínua (elástica, apoios indeslocáveis) e braço de alavanca de Leonhardt & Mönnig /
    CEB-FIP 1978 para vigas-parede contínuas: 1 ≤ l/h ≤ 3 → z = 0,2·(l + 1,5h); l/h < 1 → z = 0,5·l (vão e apoio).
    Tirante do vão na faixa inferior 0,25h − 0,05l; armadura sobre os apoios internos distribuída entre 0,2h e
    0,8h da altura (CONFERIR). Classificação NBR 6118 (22.4.1): contínua com l/h < 3.
    """
    from ..model import Material, Model, Section
    from ..solver import solve as _solve

    vaos = [float(v) for v in vaos]
    if len(vaos) < 2:
        raise ValueError("Viga-parede contínua: informe ao menos 2 vãos (biapoiada: use a viga-parede simples).")
    ptot = p + carga_inferior
    xs = [0.0]
    for v in vaos:
        xs.append(xs[-1] + v)
    m = Model("viga-parede contínua")
    mat, sec = Material("C", c.Ecs), Section.rectangle(b, h)
    nd = 20
    pts = []
    for i, L in enumerate(vaos):
        pts += [xs[i] + L * k / nd for k in range(nd)]
    pts.append(xs[-1])
    for k, x in enumerate(pts):
        m.node(f"N{k}", x, 0.0)
    for k in range(len(pts) - 1):
        m.element(f"E{k}", f"N{k}", f"N{k + 1}", mat, sec)
        m.load_element(f"E{k}", qy=-ptot, system="global")
    apo = [k for k, x in enumerate(pts) if any(abs(x - a) < 1e-9 for a in xs)]
    m.pinned(f"N{apo[0]}")
    for k in apo[1:]:
        m.roller(f"N{k}")
    r = _solve(m)
    Mn = [float(r.elements["E0"].M(0.0))] + [float(r.elements[f"E{k}"].M(pts[k + 1] - pts[k])) for k in range(len(pts) - 1)]
    R = [float(r.reaction(f"N{k}")[1]) for k in apo]
    L_ = limites_bielas(c)
    vaos_out, apoios_out, passos, ok = [], [], [], True
    lh_max = max(vaos) / h
    for i, L in enumerate(vaos):
        seg = Mn[i * nd:(i + 1) * nd + 1]
        Mpos = max(seg)
        lh = L / h
        z = 0.2 * (L + 1.5 * h) if lh >= 1 else 0.5 * L
        faixa = max(0.25 * h - 0.05 * L, 0.10 * h) if lh >= 1 else 0.15 * L
        T = Mpos / z
        As = T / s.fyd
        vaos_out.append({"vao": f"V{i + 1}", "l_h": lh, "M": Mpos, "z": z, "T": T, "As": As * 1e4, "barras": _barras(As), "faixa": faixa})
        passos += [Step(f"V{i + 1}: M positivo", "viga contínua elástica", Mpos, "kN·m", ""),
                   Step(f"V{i + 1}: braço z", "0,2(l + 1,5h) ou 0,5l", z, "m", "Leonhardt & Mönnig — CONFERIR"),
                   Step(f"V{i + 1}: tirante inferior", f"M/z/fyd, faixa de {faixa * 100:.0f} cm", As * 1e4, f"cm² → {_barras(As)}", "")]
    for j, (k, Rj) in enumerate(zip(apo, R)):
        interno = 0 < j < len(apo) - 1
        lim = L_["fcd1"] if interno else L_["fcd3"]
        sa = Rj / (b * c_apoio)
        item = {"apoio": f"A{j}", "R": Rj, "sigma": sa / 1e3, "lim": lim / 1e3}
        ok &= sa <= lim
        if interno:
            Mneg = -Mn[k]
            lmed = (vaos[j - 1] + vaos[j]) / 2
            z = 0.2 * (lmed + 1.5 * h) if lmed / h >= 1 else 0.5 * lmed
            T = Mneg / z
            As = T / s.fyd
            item.update({"M": -Mneg, "z": z, "T": T, "As": As * 1e4, "barras": _barras(As)})
            passos += [Step(f"A{j}: M negativo", "viga contínua elástica", -Mneg, "kN·m", ""),
                       Step(f"A{j}: armadura superior", f"M/z/fyd, z = {z:.2f} m; distribuir de 0,2h a 0,8h", As * 1e4,
                            f"cm² → {_barras(As)}", "Leonhardt & Mönnig — CONFERIR")]
        passos.append(Step(f"A{j}: σ sobre o apoio", "R/(b·c)", sa / 1e3, f"MPa (≤ {'fcd1, nó CCC' if interno else 'fcd3, nó CCT'} = {lim / 1e3:.1f})", "22.3"))
        apoios_out.append(item)
    As_malha = 0.00075 * b
    phi_m = next((ph for ph in (6.3, 8.0, 10.0) if bar_area(ph) / As_malha >= 0.10), 10.0)
    s_m = min(math.floor(bar_area(phi_m) / As_malha * 100) / 100, 0.20, 2 * b)
    passos.append(Step("Malha de alma (cada face, cada direção)", "0,075 %·b", As_malha * 1e4, f"cm²/m → φ{phi_m:g} c/{s_m * 100:.0f}", "22.4 — CONFERIR"))
    if carga_inferior:
        passos.append(Step("Armadura de suspensão (carga na base)", "p_inf/fyd", carga_inferior / s.fyd * 1e4, "cm²/m", "22.4"))
    zmef = None
    if mef:
        zmef = z_mef_continua(vaos, h, b, c.Ecs_MPa * 1e3, ptot, c_apoio, [v["M"] for v in vaos_out],
                              [a.get("M") for a in apoios_out])
        for v, zz in zip(vaos_out, zmef["vaos"]):
            v["z_mef"] = zz
        for a, zz in zip(apoios_out, zmef["apoios"]):
            a["z_mef"] = zz
        passos.append(Step("Braço z por MEF (chapa elástica): vãos", "M_viga/T_MEF", min(zmef["vaos"]), "m (menor)", "conferência"))
    tipo = "viga-parede contínua" if lh_max < 3 else "viga comum (l/h ≥ 3): dimensionar como viga"
    ok &= lh_max < 3
    return {"ok": bool(ok), "tipo": tipo, "vaos": vaos_out, "apoios": apoios_out, "malha": f"φ{phi_m:g} c/{s_m * 100:.0f}",
            "M": Mn, "x": pts, "xs": xs, "R": R, "passos": passos, "fcd1": L_["fcd1"] / 1e3, "fcd3": L_["fcd3"] / 1e3}


def z_mef_continua(vaos, h, b, E, p, c_apoio, M_vaos, M_apoios, n_por_vao=24):
    """Braços elásticos por chapa QM6: z = M/T, T = resultante de tração (σx > 0) na seção (meio do vão: tração
    inferior; apoio interno: tração superior)."""
    import numpy as np

    from ..fem.membrane import MembraneModel
    from ..fem.mesh import rectangle

    n_por_vao += n_por_vao % 2
    xs = np.concatenate([[0.0], np.cumsum(vaos)])
    Lt = float(xs[-1])
    nx = n_por_vao * len(vaos)
    ny = max(8, round(nx * h / Lt))
    mesh = rectangle(Lt, h, nx, ny)
    mm = MembraneModel(mesh, E, 0.2, b)
    X, Y = mesh.nodes.T
    base = np.flatnonzero(np.isclose(Y, 0.0))
    for j, xa in enumerate(xs):
        sel = base[np.abs(X[base] - xa) <= c_apoio / 2 + 1e-9]
        mm.fix(sel, ux=(j == 0), uy=True)
    mm.edge_load(np.flatnonzero(np.isclose(Y, h)), ty=-p)
    r = mm.solve()
    nd = r.nodal()

    def T_em(x, sinal):
        col = np.flatnonzero(np.isclose(X, x, atol=Lt / nx / 2 + 1e-9))
        col = col[np.isclose(X[col], X[col][np.argmin(np.abs(X[col] - x))])]
        o = np.argsort(Y[col])
        yy, sx = Y[col][o], nd["sx"][col][o]
        yf = np.linspace(0, h, 2001)
        sxf = np.maximum(np.interp(yf, yy, sx), 0)
        return float(np.trapezoid(sxf, yf)) * b
    zv = [M / T_em((xs[i] + xs[i + 1]) / 2, 1) for i, M in enumerate(M_vaos)]
    za = [(-M) / T_em(xs[j], -1) if M is not None else None for j, M in enumerate(M_apoios)]
    return {"vaos": zv, "apoios": za}
