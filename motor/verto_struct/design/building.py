"""Edifício 3D de concreto armado em malha ortogonal — análise global (pórtico espacial do motor).

Modelo:
  - pilares nos cruzamentos da malha (engastados na fundação), vigas nas linhas da malha;
  - planta irregular: seção própria por pilar, pilares e vigas suprimidos, painéis sem laje (L, U, vazios);
    pilar-parede como barra de seção alongada (núcleos em U/L não são modelados como peça única);
  - lajes como diafragma: diagonais de treliça no plano de cada painel (rigidez axial da laje, E·t·1 m) — tornam o
    pavimento praticamente indeformável no plano sem impedir a flexão das vigas;
  - cargas das lajes para as vigas pelas áreas de influência a 45° (triângulos nos lados menores, trapézios nos
    maiores), aplicadas como carga uniforme equivalente (mesma resultante) — adequado para a análise global;
  - casos: G (peso próprio, revestimento, paredes), Q, vento X e Y com excentricidade ±0,075·dimensão (NBR 6123:2023),
    desaprumo global X e Y (NBR 6118:2023, 11.3.3.4.1). Combinações por superposição linear.
Estabilidade: γz por direção com rigidez reduzida (pilares 0,8·Eci·Ic, vigas 0,4·Eci·Ic — 15.7.3).
Serviço: deslocamento no topo ψ1·W ≤ H/1700 e entre pavimentos ≤ h/850 (13.3 — CONFERIR).
"""
from __future__ import annotations

import math

import numpy as np

from ..frame3d import Model3D, Section3D, solve3d
from ..model import Material
from .combos import PSI
from .materials import Concrete, Step
from .wind import forcas_vento

GAMMA_C = 25.0
MAX_NOS = 400


def _cargas_laje(lx: float, ly: float, w: float) -> dict:
    """Carga uniforme equivalente (kN/m) que um painel lx × ly com carga w (kN/m²) passa a cada lado (45°)."""
    s = min(lx, ly)
    A_tri = s * s / 4
    A_trap = (lx * ly - 2 * A_tri) / 2
    if lx <= ly:     # lados de comprimento lx (paralelos a x) são os menores → triângulo
        return {"x": w * A_tri / lx, "y": w * A_trap / ly}
    return {"x": w * A_trap / lx, "y": w * A_tri / ly}


def edificio(vaos_x: list, vaos_y: list, n_pav: int, pe_direito: float, pilar: tuple, viga: tuple, t_laje: float,
             c: Concrete, g_rev: float = 1.0, q: float = 2.0, parede: float = 0.0, V0: float = 40.0, Ca_x: float = 1.2,
             Ca_y: float = 1.2, categoria: int = 4, grupo_s3: int = 2, uso: str = "residencial",
             excentricidade: float = 0.075, dimensionar: bool = False, grupo_pav: int = 2,
             cobrimento_viga: float = 0.03, cobrimento_pilar: float = 0.03, secoes_pilar: dict | None = None,
             sem_viga: list | None = None, sem_laje: list | None = None) -> dict:
    """Análise global. vaos em m; pilar = (bx, by) m; viga = (bw, h) m; cargas em kN/m² e kN/m (parede em todas as vigas).

    secoes_pilar: {(i, j): (bx, by) ou None para não ter pilar}; índices a partir de 0.
    sem_viga: [("X"|"Y", i, j)] — viga que sai do cruzamento (i, j) na direção indicada.
    sem_laje: [(i, j)] — painéis sem laje (recortes e vazios).
    """
    xs = np.concatenate([[0.0], np.cumsum(vaos_x)])
    ys = np.concatenate([[0.0], np.cumsum(vaos_y)])
    nx, ny = len(xs), len(ys)
    secoes_pilar, sem_viga, sem_laje = dict(secoes_pilar or {}), set(sem_viga or []), set(sem_laje or [])
    for i, j in secoes_pilar:
        if not (0 <= i < nx and 0 <= j < ny):
            raise ValueError(f"Pilar P{i + 1}.{j + 1} fora da malha.")
    for i, j in sem_laje:
        if not (0 <= i < nx - 1 and 0 <= j < ny - 1):
            raise ValueError(f"Painel {i + 1}.{j + 1} fora da malha.")
    paineis = [(i, j) for i in range(nx - 1) for j in range(ny - 1) if (i, j) not in sem_laje]
    if not paineis:
        raise ValueError("Não sobrou nenhum painel de laje.")
    ativos = sorted({(i + a, j + b) for i, j in paineis for a in (0, 1) for b in (0, 1)})
    adj_x = lambda i, j: [p for p in ((i, j - 1), (i, j)) if p in paineis]
    adj_y = lambda i, j: [p for p in ((i - 1, j), (i, j)) if p in paineis]
    vig_x = [(i, j) for i in range(nx - 1) for j in range(ny) if adj_x(i, j) and ("X", i, j) not in sem_viga]
    vig_y = [(i, j) for i in range(nx) for j in range(ny - 1) if adj_y(i, j) and ("Y", i, j) not in sem_viga]
    sec_p = {n_: tuple(secoes_pilar.get(n_, pilar)) for n_ in ativos if secoes_pilar.get(n_, pilar) is not None}
    if not sec_p:
        raise ValueError("Não há pilares.")
    for i, j in ativos:
        if (i, j) not in sec_p:
            apoios_viga = sum(v in vig_x for v in ((i, j), (i - 1, j))) + sum(v in vig_y for v in ((i, j), (i, j - 1)))
            if apoios_viga < 2:
                raise ValueError(f"Cruzamento {i + 1}.{j + 1} sem pilar precisa de pelo menos duas vigas.")
    if len(ativos) * (n_pav + 1) > MAX_NOS:
        raise ValueError(f"Modelo grande demais para o navegador ({len(ativos) * (n_pav + 1)} nós; máx. {MAX_NOS}).")
    # lados com viga que recebem a laje de cada painel
    lados = {}
    for i, j in paineis:
        ls = [("x", v) for v in ((i, j), (i, j + 1)) if v in vig_x] + [("y", v) for v in ((i, j), (i + 1, j)) if v in vig_y]
        if not ls:
            raise ValueError(f"Painel {i + 1}.{j + 1} sem nenhuma viga de apoio.")
        lados[(i, j)] = ls
    irregular = bool(secoes_pilar or sem_viga or sem_laje)
    Lx, Ly, Htot = float(xs[-1]), float(ys[-1]), n_pav * pe_direito
    Eci, Ecs = c.Eci_MPa * 1e3, c.Ecs_MPa * 1e3
    bw, hv = viga
    psi = PSI[uso]

    # ---------------------------------------------------------------- vento por pavimento (prédio inteiro)
    zs = [pe_direito * (k + 1) for k in range(n_pav)]
    wx = forcas_vento(V0, zs, Ly, Ca_x, categoria, 1.0, grupo_s3, Lx)        # vento em X atinge a fachada de largura Ly
    wy = forcas_vento(V0, zs, Lx, Ca_y, categoria, 1.0, grupo_s3, Ly)
    Fx = [p["F"] for p in wx["pavimentos"]]
    Fy = [p["F"] for p in wy["pavimentos"]]

    # ---------------------------------------------------------------- pesos por pavimento (para desaprumo e γz)
    area = sum(vaos_x[i] * vaos_y[j] for i, j in paineis)
    comp_vigas = sum(vaos_x[i] for i, _ in vig_x) + sum(vaos_y[j] for _, j in vig_y)
    P_G = area * (GAMMA_C * t_laje + g_rev) + comp_vigas * (GAMMA_C * bw * (hv - t_laje) + parede) \
        + sum(GAMMA_C * a * b * pe_direito for a, b in sec_p.values())
    P_Q = area * q
    # desaprumo (11.3.3.4.1): θ1 = 1/(100√H) entre 1/300 (mín.) e 1/200; θa = θ1·√((1 + 1/n)/2), n = prumadas
    th1 = min(max(1 / (100 * math.sqrt(Htot)), 1 / 300), 1 / 200)
    n_prum = len(sec_p)
    tha = th1 * math.sqrt((1 + 1 / n_prum) / 2)
    Fd_des = [tha * (P_G + P_Q)] * n_pav

    def montar(fator_pilar=1.0, fator_viga=1.0, E=Ecs):
        m = Model3D("edifício")
        mp, mv = Material("pilar", E * fator_pilar), Material("viga", E * fator_viga)
        md = Material("laje (diafragma)", Ecs)
        # h local y (= global x) = bx; b local z (= global y) = by
        sps = {n_: Section3D.rectangle(by, bx) for n_, (bx, by) in sec_p.items()}
        sv = Section3D.rectangle(bw, hv)
        Ad = t_laje * 1.0
        sd = Section3D("diafragma", Ad, 1e-8, 1e-8, 1e-8)
        for k in range(n_pav + 1):
            for i, j in (ativos if k else sec_p):
                m.node(f"N{k}_{i}_{j}", float(xs[i]), float(ys[j]), k * pe_direito)
        for i, j in sec_p:
            m.fixed(f"N0_{i}_{j}")
        for k in range(1, n_pav + 1):
            for i, j in sec_p:
                m.element(f"P{k}_{i}_{j}", f"N{k-1}_{i}_{j}", f"N{k}_{i}_{j}", mp, sps[(i, j)])
            for i, j in vig_x:
                m.element(f"VX{k}_{i}_{j}", f"N{k}_{i}_{j}", f"N{k}_{i+1}_{j}", mv, sv)
            for i, j in vig_y:
                m.element(f"VY{k}_{i}_{j}", f"N{k}_{i}_{j}", f"N{k}_{i}_{j+1}", mv, sv)
            for i, j in paineis:
                    m.element(f"D{k}_{i}_{j}a", f"N{k}_{i}_{j}", f"N{k}_{i+1}_{j+1}", md, sd, kind="truss")
                    m.element(f"D{k}_{i}_{j}b", f"N{k}_{i+1}_{j}", f"N{k}_{i}_{j+1}", md, sd, kind="truss")
        # ---- cargas verticais
        wG = GAMMA_C * t_laje + g_rev
        for k in range(1, n_pav + 1):
            qx = {v: [0.0, 0.0] for v in vig_x}    # (G, Q) por viga X
            qy = {v: [0.0, 0.0] for v in vig_y}
            for i, j in paineis:
                lx, ly = vaos_x[i], vaos_y[j]
                for t, w in ((0, wG), (1, q)):
                    r = _cargas_laje(lx, ly, w)
                    # resultante dos lados sem viga é redistribuída aos lados com viga
                    recebe = sum(r[d_] * (lx if d_ == "x" else ly) for d_, _ in lados[(i, j)])
                    fat = w * lx * ly / recebe if recebe else 0.0      # w = 0: sem carga
                    for d_, v in lados[(i, j)]:
                        (qx if d_ == "x" else qy)[v][t] += r[d_] * fat
            pp_v = GAMMA_C * bw * (hv - t_laje) + parede
            for (i, j), (g_, q_) in qx.items():
                m.load_element(f"VX{k}_{i}_{j}", qz=-(g_ + pp_v), system="global", case="G")
                if q_:
                    m.load_element(f"VX{k}_{i}_{j}", qz=-q_, system="global", case="Q")
            for (i, j), (g_, q_) in qy.items():
                m.load_element(f"VY{k}_{i}_{j}", qz=-(g_ + pp_v), system="global", case="G")
                if q_:
                    m.load_element(f"VY{k}_{i}_{j}", qz=-q_, system="global", case="Q")
            for (i, j), (bx, by) in sec_p.items():
                m.load_element(f"P{k}_{i}_{j}", qz=-GAMMA_C * bx * by, system="global", case="G")
        # ---- horizontais: força do pavimento distribuída nos nós + binário da excentricidade
        nos = ativos
        yc = float(np.mean([ys[j] for _, j in nos]))          # centro dos nós: garante resultante exata
        xc = float(np.mean([xs[i] for i, _ in nos]))
        sy2 = sum((ys[j] - yc) ** 2 for i, j in nos)
        sx2 = sum((xs[i] - xc) ** 2 for i, j in nos)
        for k in range(1, n_pav + 1):
            for sgn, suf in ((1, "a"), (-1, "b")):
                # resultante no meio da fachada ± excentricidade
                Mt_x = (Ly / 2 + sgn * excentricidade * Ly - yc) * Fx[k - 1]
                Mt_y = (Lx / 2 + sgn * excentricidade * Lx - xc) * Fy[k - 1]
                for i, j in nos:
                    fx = Fx[k - 1] / len(nos) + (Mt_x * (ys[j] - yc) / sy2 if sy2 else 0.0)
                    fy = Fy[k - 1] / len(nos) + (Mt_y * (xs[i] - xc) / sx2 if sx2 else 0.0)
                    m.load_node(f"N{k}_{i}_{j}", Fx=fx, case="WX" + suf)
                    m.load_node(f"N{k}_{i}_{j}", Fy=fy, case="WY" + suf)
            for i, j in nos:
                m.load_node(f"N{k}_{i}_{j}", Fx=Fd_des[k - 1] / len(nos), case="DX")
                m.load_node(f"N{k}_{i}_{j}", Fy=Fd_des[k - 1] / len(nos), case="DY")
        return m

    # ---------------------------------------------------------------- análise elástica (Ecs) por caso
    m = montar()
    casos = ["G", "Q", "WXa", "WXb", "WYa", "WYb", "DX", "DY"]
    R = {cs: solve3d(m, case=cs) for cs in casos}
    nos_xy = ativos
    base = list(sec_p)

    def desl(res, k, comp):
        if k == 0:
            return 0.0
        return float(np.mean([res.displacement(f"N{k}_{i}_{j}")[comp] for i, j in nos_xy]))

    def desl_max(res, k, comp):
        if k == 0:
            return 0.0
        return float(np.max([abs(res.displacement(f"N{k}_{i}_{j}")[comp]) for i, j in nos_xy]))

    # vento × desaprumo (11.3.3.4.1): momentos de tombamento na base
    MW = {"X": sum(F * z for F, z in zip(Fx, zs)), "Y": sum(F * z for F, z in zip(Fy, zs))}
    MD = sum(F * z for F, z in zip(Fd_des, zs))
    regra = {}
    for d_ in ("X", "Y"):
        if 0.3 * MW[d_] > MD:
            regra[d_] = ("vento", {"W": 1.0, "D": 0.0})
        elif MW[d_] < 0.3 * MD:
            regra[d_] = ("desaprumo", {"W": 0.0, "D": 1.0})
        else:
            regra[d_] = ("vento + desaprumo", {"W": 1.0, "D": 1.0})

    # ---------------------------------------------------------------- γz (rigidez reduzida)
    mr = montar(0.8, 0.4, Eci)
    psi0 = psi[0]
    gz = {}
    for d_, comp, Fh in (("X", 0, Fx), ("Y", 1, Fy)):
        fW, fD = regra[d_][1]["W"], regra[d_][1]["D"]
        fac = {"G": 1.4, "Q": 1.4 * psi0, f"W{d_}a": 1.4 * fW, f"D{d_}": 1.4 * fD}
        rr = solve3d(mr, factors=fac)
        dlt = [desl(rr, k, comp) for k in range(1, n_pav + 1)]
        Pd = 1.4 * (P_G + psi0 * P_Q)
        dM = sum(Pd * abs(v) for v in dlt)
        M1 = sum(1.4 * (fW * F + fD * Fd) * z for F, Fd, z in zip(Fh, Fd_des, zs))
        gz[d_] = 1 / (1 - dM / M1) if dM < M1 else math.inf
    amp = {d_: (0.95 * gz[d_] if gz[d_] > 1.1 else 1.0) for d_ in gz}

    # ---------------------------------------------------------------- combinações (superposição)
    def H(d_, e):          # caso horizontal composto para a direção, com amplificação de 2ª ordem
        fW, fD = regra[d_][1]["W"], regra[d_][1]["D"]
        return {f"W{d_}{e}": fW * amp[d_], f"D{d_}": fD * amp[d_]}

    combos = {"ELU 1,4(G+Q)": {"G": 1.4, "Q": 1.4}}
    for d_ in ("X", "Y"):
        for e in ("a", "b"):
            for sg in (1, -1):
                h = {k: 1.4 * v * sg for k, v in H(d_, e).items()}
                h06 = {k: 1.4 * 0.6 * v * sg for k, v in H(d_, e).items()}
                s = "+" if sg > 0 else "−"
                combos[f"ELU Q princ. {s}{d_}{e}"] = {"G": 1.4, "Q": 1.4, **h06}
                combos[f"ELU W princ. {s}{d_}{e}"] = {"G": 1.4, "Q": 1.4 * psi0, **h}
                combos[f"ELU W princ. G fav. {s}{d_}{e}"] = {"G": 1.0, **h}

    def comb_reac(no, fac):
        return sum(f * R[cs].reaction(no) for cs, f in fac.items() if f)

    pilares = []
    for i, j in base:
        no = f"N0_{i}_{j}"
        el = f"P1_{i}_{j}"
        Nk_G = float(R["G"].reaction(no)[2]); Nk_Q = float(R["Q"].reaction(no)[2])
        Nd = [float(comb_reac(no, f)[2]) for f in combos.values()]
        Mbase = [comb_reac(no, f)[3:5] for f in combos.values()]
        iN = int(np.argmax(Nd))
        mxs = [float(abs(mb[0])) for mb in Mbase]
        mys = [float(abs(mb[1])) for mb in Mbase]
        # cargas características para fundação: G, Q e o maior acréscimo/alívio pelo vento
        dW = max(abs(float(R[cs].reaction(no)[2])) for cs in ("WXa", "WXb", "WYa", "WYb"))
        Mk_W = max(float(np.hypot(*R[cs].reaction(no)[3:5])) for cs in ("WXa", "WXb", "WYa", "WYb"))
        pilares.append({"id": f"P{i + 1}.{j + 1}", "i": i, "j": j, "bx": sec_p[(i, j)][0], "by": sec_p[(i, j)][1], "x": float(xs[i]), "y": float(ys[j]),
                        "Nk_G": Nk_G, "Nk_Q": Nk_Q, "Nk_W": dW, "Mk_W": Mk_W,
                        "Nd_max": max(Nd), "Nd_min": min(Nd), "combo_Nmax": list(combos)[iN],
                        "Mxd_base": max(mxs), "Myd_base": max(mys)})

    # vigas: envoltória ELU do momento (1º e último pavimento ilustram o padrão)
    def env_vigas(k):
        out = []
        for eid in [e for e in m.elements if e.startswith(f"VX{k}_") or e.startswith(f"VY{k}_")]:
            L = R["G"].elements[eid].L
            xsv = np.linspace(0, L, 11)
            Ms = []
            for fac in combos.values():
                Mc = sum(f * np.asarray(R[cs].elements[eid].Mz(xsv)) for cs, f in fac.items() if f)
                Ms.append(Mc)
            Ms = np.array(Ms)
            out.append({"id": eid, "L": L, "Md_pos": float(max(Ms.max(), 0)), "Md_neg": float(min(Ms.min(), 0))})
        return out

    vigas_1 = env_vigas(1)
    # deslocamentos em serviço: frequente (ψ1 do vento = 0,3)
    psi1W = PSI["vento"][1]
    topo = {}
    entre = {}
    for d_, comp in (("X", 0), ("Y", 1)):
        perfis = []
        for e in ("a", "b"):
            perfis.append([desl_max(R[f"W{d_}{e}"], k, comp) for k in range(n_pav + 1)])
        p = np.max(np.array(perfis), axis=0)
        topo[d_] = psi1W * p[-1]
        entre[d_] = psi1W * float(np.max(np.diff(p)))
    lim_topo, lim_entre = Htot / 1700, pe_direito / 850
    perfil = {d_: [psi1W * desl(R[f"W{d_}a"], k, comp) for k in range(n_pav + 1)] for d_, comp in (("X", 0), ("Y", 1))}

    # verificação de equilíbrio global (controle)
    def soma_reac(res, comp):
        return float(sum(res.reaction(f"N0_{i}_{j}")[comp] for i, j in base))
    ctrl = {"G": soma_reac(R["G"], 2) - (n_pav * P_G), "WX": soma_reac(R["WXa"], 0) + sum(Fx),
            "WY": soma_reac(R["WYa"], 1) + sum(Fy)}

    passos = [Step("Malha", f"{len(sec_p)} pilares; {n_pav} pavimentos; área {area:.0f} m²/pav.", Lx, f"× {Ly:.2f} m; H = {Htot:.2f} m", ""),
              Step("Peso por pavimento G / Q", "lajes + vigas + paredes + pilares", P_G, f"/ {P_Q:.0f} kN", ""),
              Step("Vento total X / Y", "NBR 6123 (fachadas Ly e Lx)", sum(Fx), f"/ {sum(Fy):.0f} kN", "NBR 6123:2023"),
              Step("Excentricidade do vento", f"± {excentricidade:g}·dimensão", excentricidade * Ly, f"m (X) / {excentricidade * Lx:.2f} m (Y)", "NBR 6123 — CONFERIR"),
              Step("Desaprumo θ1 / θa", "1/(100√H), entre 1/300 e 1/200; θa = θ1·√((1+1/n)/2)", th1, f"/ {tha:.5f} rad", "NBR 6118 11.3.3.4.1"),
              Step("Momento na base: vento X / Y / desaprumo", "Σ F·z", MW["X"], f"/ {MW['Y']:.0f} / {MD:.0f} kN·m", ""),
              Step("Ação horizontal adotada X / Y", "regra dos 30 %", 0.0, f"{regra['X'][0]} / {regra['Y'][0]}", "11.3.3.4.1 — CONFERIR"),
              Step("γz X / Y", "rigidez reduzida (0,8 pilares, 0,4 vigas)", gz["X"], f"/ {gz['Y']:.3f}", "15.5.3"),
              Step("Majoração das horizontais X / Y", "0,95·γz se γz > 1,1", amp["X"], f"/ {amp['Y']:.3f}", "15.7.2 — CONFERIR"),
              Step("Desl. topo (frequente) X / Y", "ψ1 = 0,3 do vento", topo["X"] * 1e3, f"/ {topo['Y'] * 1e3:.1f} mm (lim. {lim_topo * 1e3:.1f})", "13.3 — CONFERIR"),
              Step("Desl. entre pavimentos X / Y", "máximo", entre["X"] * 1e3, f"/ {entre['Y'] * 1e3:.1f} mm (lim. {lim_entre * 1e3:.1f})", "13.3 — CONFERIR"),
              Step("Controle: ΣRz − ΣG", "equilíbrio vertical", ctrl["G"], "kN", "≈ 0"),
              Step("Controle: ΣRx + ΣFx", "equilíbrio horizontal", ctrl["WX"], "kN", "≈ 0")]
    ok = max(gz.values()) <= 1.3 and max(topo.values()) <= lim_topo and max(entre.values()) <= lim_entre
    dim = None
    if dimensionar:
        dim = _dimensionar(m, R, combos, sec_p, n_pav, pe_direito, bw, hv, c, grupo_pav,
                           cobrimento_viga, cobrimento_pilar, area * n_pav)
        ok = ok and dim["ok"]
    return {"ok": bool(ok), "dim": dim, "gz": gz, "amp": amp, "regra": {k: v[0] for k, v in regra.items()}, "topo": topo,
            "entre": entre, "lim_topo": lim_topo, "lim_entre": lim_entre, "pilares": pilares, "vigas_1": vigas_1,
            "perfil": perfil, "Fx": Fx, "Fy": Fy, "Fdes": Fd_des, "P_G": P_G, "P_Q": P_Q, "controle": ctrl,
            "xs": xs.tolist(), "ys": ys.tolist(), "irregular": irregular,
            "vigas_planta": [["X", i, j] for i, j in vig_x] + [["Y", i, j] for i, j in vig_y], "area": area, "n_pav": n_pav, "pe_direito": pe_direito, "combos": list(combos),
            "passos": passos}


# ====================================================================== dimensionamento de todos os elementos
def _arranjo_pilar(b, h, cob):
    """Barras por face com espaçamento entre eixos ≤ 40 cm (18.4.2.2 — CONFERIR)."""
    n = lambda lado: max(2, math.ceil((lado - 2 * (cob + 0.015)) / 0.40) + 1)
    return n(b), n(h)


def _dimensionar(m, R, combos, sec_p, n_pav, pe, bw, hv, c, grupo, cob_v, cob_p, area_total):
    """Pilares (flexão composta oblíqua + 2ª ordem local, por lance de 'grupo' pavimentos) e vigas (flexão, cortante)
    de todos os pavimentos, a partir das combinações ELU da análise global."""
    from .beam import cortante_modelo1, estribos, flexao_retangular
    from .column import pilar_retangular
    from .materials import Steel, bar_area
    s = Steel()

    def comb_el(eid, fac, x):
        e0 = R["G"].elements[eid]
        tot = np.zeros(4)
        for cs, f in fac.items():
            if f:
                e = R[cs].elements[eid]
                tot += f * np.array([e.N(x), e.My(x), e.Mz(x), 0.0])
        return tot

    # ---------------- pilares
    cache, pilares, kg_p = {}, [], 0.0
    lances = [list(range(k, min(k + grupo, n_pav + 1))) for k in range(1, n_pav + 1, grupo)]
    arranjos = {}
    for (i, j), (bx, by) in sec_p.items():
            nbx, nby = arranjos[(i, j)] = _arranjo_pilar(bx, by, cob_p)
            for lan in lances:
                k = lan[0]                               # pavimento mais baixo do lance governa (maior N)
                eid = f"P{k}_{i}_{j}"
                L = R["G"].elements[eid].L
                cand = []
                for nome, fac in combos.items():
                    b0, t0 = comb_el(eid, fac, 0.0), comb_el(eid, fac, L)
                    Nd = -b0[0]
                    cand.append((nome, Nd, t0[1], b0[1], t0[2], b0[2]))
                # triagem: maior N e maior momento combinado (2 combinações por lance)
                c1 = max(cand, key=lambda t: t[1])
                c2 = max(cand, key=lambda t: max(abs(t[2]), abs(t[3])) / by + max(abs(t[4]), abs(t[5])) / bx)
                melhor = None
                for nome, Nd, Mxt, Mxb, Myt, Myb in {c1[0]: c1, c2[0]: c2}.values():
                    if Nd <= 0:
                        continue
                    chave = (bx, by) + tuple(round(v, 0) for v in (Nd, abs(Mxt), abs(Mxb), abs(Myt), abs(Myb)))
                    if chave not in cache:
                        cache[chave] = pilar_retangular(Nd, bx, by, pe, pe, c, s, Mx_topo=Mxt, Mx_base=Mxb, My_topo=Myt,
                                                        My_base=Myb, cover_to_bar_center=cob_p + 0.015, n_x=nbx, n_y=nby,
                                                        rapido=True)
                    rr = cache[chave]
                    if not rr.get("ok", False) and "motivo" in rr:
                        melhor = (float("inf"), nome, rr, Nd)
                        break
                    if melhor is None or rr["As_cm2"] > melhor[0]:
                        melhor = (rr["As_cm2"], nome, rr, Nd)
                As, nome, rr, Nd = melhor
                ok_p = rr.get("ok", False)
                pilares.append({"id": f"P{i + 1}.{j + 1}", "lance": f"{lan[0]}–{lan[-1]}" if len(lan) > 1 else f"{lan[0]}",
                                "Nd": float(Nd), "combo": nome, "As": As if math.isfinite(As) else None,
                                "arranjo": rr.get("arranjo", "rever seção"), "governa": rr.get("governa", rr.get("motivo", "")),
                                "taxa": (As / (bx * by * 1e4) * 100) if math.isfinite(As) else None, "ok": bool(ok_p),
                                "bx": bx, "by": by, "nx": nbx, "ny": nby, "phi": rr.get("phi_mm"), "n_pav": len(lan),
                                "tracao": bool(min(t[1] for t in cand) < 0)})
                if math.isfinite(As):
                    kg_p += As * 1e-4 * pe * len(lan) * 7850 * 1.10      # +10 % traspasse/estribos
    # ---------------- vigas
    d = hv - cob_v - 0.005 - 0.01
    vigas, kg_v = [], 0.0
    for eid in [e for e in m.elements if e.startswith("VX") or e.startswith("VY")]:
        L = R["G"].elements[eid].L
        xs = np.linspace(0, L, 11)
        Ms, Vs = [], []
        for fac in combos.values():
            Ms.append(sum(f * np.asarray(R[cs].elements[eid].Mz(xs)) for cs, f in fac.items() if f))
            Vs.append(sum(f * np.asarray(R[cs].elements[eid].Vy(xs)) for cs, f in fac.items() if f))
        Ms, Vs = np.array(Ms), np.array(Vs)
        Mp = float(max(Ms.max(), 0.0))                      # todas as seções (viga apoiada em viga)
        Mn = float(max(-Ms.min(), 0.0))
        Vd = float(np.abs(Vs).max())
        fp = flexao_retangular(Mp, bw, hv, d, c, s) if Mp > 0 else None
        fn = flexao_retangular(Mn, bw, hv, d, c, s) if Mn > 0 else None
        ct = cortante_modelo1(Vd, bw, d, c, s)
        est = estribos(ct["Asw_s"], ct["s_max"])
        okv = ct["ok"] and (fp is None or (fp["ok"] and fp["As2"] == 0)) and (fn is None or (fn["ok"] and fn["As2"] == 0))
        k = int(eid[2:].split("_")[0])
        Asp = fp["As"] if fp else 0.0
        Asn = fn["As"] if fn else 0.0
        vigas.append({"id": eid, "pav": k, "L": L, "Md_pos": Mp, "Md_neg": Mn, "Vd": Vd, "As_pos": Asp * 1e4,
                      "As_neg": Asn * 1e4, "estribos": est["texto"], "ok": bool(okv)})
        Asw = bar_area(est["phi_mm"] or 6.3) * 2 / ((est.get("s_cm") or 15) / 100) if est.get("phi_mm") else 0.0
        kg_v += (Asp * L + Asn * 0.6 * L + Asw * 2 * (bw + hv) * L) * 7850 * 1.10
    ok = all(p["ok"] for p in pilares) and all(v["ok"] for v in vigas)
    detalhe = _detalhar_vigas(m, R, combos, sec_p, bw, hv, c, s, cob_v, grupo)
    return {"ok": bool(ok), "pilares": pilares, "vigas": vigas, "kg_pilares": kg_p, "kg_vigas": kg_v, "detalhe_vigas": detalhe,
            "taxa_kg_m2": (kg_p + kg_v) / area_total, "arranjo_pilar": next(iter(arranjos.values())), "n_calc_pilar": len(cache)}


# ====================================================================== detalhamento das vigas contínuas
def _cadeias(m):
    """Vigas contínuas: elementos VX/VY consecutivos na mesma linha e pavimento → (pav, dir, linha, [(pos, eid)])."""
    import re
    grupos = {}
    for eid in m.elements:
        mm = re.fullmatch(r"V([XY])(\d+)_(\d+)_(\d+)", eid)
        if not mm:
            continue
        d, k, i, j = mm[1], int(mm[2]), int(mm[3]), int(mm[4])
        pos, linha = (i, j) if d == "X" else (j, i)
        grupos.setdefault((k, d, linha), []).append((pos, eid))
    out = []
    for (k, d, linha), lst in sorted(grupos.items()):
        lst.sort()
        atual = [lst[0]]
        for a in lst[1:]:
            if a[0] == atual[-1][0] + 1:
                atual.append(a)
            else:
                out.append((k, d, linha, atual))
                atual = [a]
        out.append((k, d, linha, atual))
    return out


def _detalhar_vigas(m, R, combos, sec_p, bw, hv, c, s, cob, grupo=2):
    """Detalha cada viga contínua com detalhar_viga, pela envoltória ELU de todas as combinações e dos pavimentos do
    mesmo lance ('grupo' pavimentos, como nos pilares); resultados iguais em lances diferentes são agrupados."""
    from .detailing import detalhar_viga
    env = {}
    for k, d, linha, cadeia in _cadeias(m):
        xg, Mmax, Mmin, vaos, Vf, nos = [], [], [], [], [], []
        x0 = 0.0
        for q, (pos, eid) in enumerate(cadeia):
            L = R["G"].elements[eid].L
            xs = np.linspace(0, L, 21)
            Ms = np.array([sum(f * np.asarray(R[cs].elements[eid].Mz(xs)) for cs, f in fac.items() if f) for fac in combos.values()])
            Vs = np.array([sum(f * np.asarray(R[cs].elements[eid].Vy(xs)) for cs, f in fac.items() if f) for fac in combos.values()])
            mx, mn = Ms.max(axis=0), Ms.min(axis=0)
            if q:
                Mmax[-1], Mmin[-1] = max(Mmax[-1], mx[0]), min(Mmin[-1], mn[0])
                xs, mx, mn = xs[1:], mx[1:], mn[1:]
            xg += list(x0 + xs)
            Mmax += list(mx)
            Mmin += list(mn)
            vaos.append(L)
            Vf.append((float(np.abs(Vs[:, 0]).max()), float(np.abs(Vs[:, -1]).max())))
            x0 += L
            nos.append(pos)
        nos.append(nos[-1] + 1)
        chave = (d, linha, nos[0], tuple(round(v, 4) for v in vaos), (k - 1) // grupo)
        e = env.setdefault(chave, {"x": np.array(xg), "Mmax": np.array(Mmax), "Mmin": np.array(Mmin), "Vf": Vf,
                                   "vaos": vaos, "nos": nos, "pavs": []})
        e["Mmax"] = np.maximum(e["Mmax"], Mmax)
        e["Mmin"] = np.minimum(e["Mmin"], Mmin)
        e["Vf"] = [(max(a[0], b[0]), max(a[1], b[1])) for a, b in zip(e["Vf"], Vf)]
        e["pavs"].append(k)
    unicos = {}
    for (d, linha, ini, _, _), e in env.items():
        nos, vaos = e["nos"], e["vaos"]
        larg = []
        for pos in nos:
            ij = (pos, linha) if d == "X" else (linha, pos)
            sp = sec_p.get(ij)
            larg.append((sp[0] if d == "X" else sp[1]) if sp else bw)
        ref = max(float(e["Mmax"].max()), 1e-6)
        eng = (bool(e["Mmin"][0] < -0.05 * ref), bool(e["Mmin"][-1] < -0.05 * ref))
        try:
            det = detalhar_viga(e["x"], e["Mmax"], e["Mmin"], vaos, e["Vf"], bw, hv, cob, c, s, apoios_larg=larg, engaste=eng)
        except ValueError as exc:
            det = {"ok": False, "erro": str(exc)}
        nome = f"V{d}{linha + 1}" + (f"-{ini + 1}" if ini else "")
        if "erro" in det:
            assin = ("erro", nome, e["pavs"][0])
        else:
            assin = (nome, tuple((p["tipo"], p["n"], p["phi"], round(p["x0"], 2), round(p["x1"], 2)) for p in det["posicoes"]),
                     tuple((q["n"], q["phi"], q["s"]) for q in det["estribos"]))
        if assin in unicos:
            unicos[assin]["pavs"] += e["pavs"]
        else:
            unicos[assin] = {"id": nome, "dir": d, "linha": linha + 1, "inicio": ini + 1, "pavs": list(e["pavs"]), "vaos": vaos,
                             "apoios": ["P" if sec_p.get((p, linha) if d == "X" else (linha, p)) else "V" for p in nos],
                             "det": det}
    out = sorted(unicos.values(), key=lambda v: (v["dir"], v["linha"], v["inicio"], v["pavs"][0]))
    for v in out:
        p = sorted(v["pavs"])
        v["pavs"] = p
        v["pav_txt"] = f"{p[0]}" if len(p) == 1 else (f"{p[0]}–{p[-1]}" if p == list(range(p[0], p[-1] + 1)) else ", ".join(map(str, p)))
        v["titulo"] = f"{v['id']} (pav. {v['pav_txt']})"
    return out
