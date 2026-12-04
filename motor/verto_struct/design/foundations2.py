"""Fundações — parte 2: sapata de divisa com viga alavanca, sapata associada, recalque por Schmertmann (SPT)
e bloco sobre n estacas pelo método do CEB-70.

Normas: ABNT NBR 6122:2022 e NBR 6118:2023 (22.6, 22.7). Métodos clássicos com a fonte em cada função.
Itens CONFERIR: alívio de 50 % no pilar interno (NBR 6122), correlações E = α·K·N (Teixeira & Godoy, 1996),
recalque admissível, critérios do CEB-70 para blocos. Unidades: kN, m, kPa.
"""
from __future__ import annotations

import math

import numpy as np

from ..model import Material, Model, Section
from ..solver import solve
from .beam import cortante_modelo1, estribos, flexao_retangular
from .foundations import cargas_estacas, sapata_isolada
from .materials import Concrete, Step, Steel, bar_area, choose_bars

GAMMA_F = 1.4


def _rnd(v, p=0.05):
    return math.ceil(v / p - 1e-9) * p


def _barras(As, phis=(10.0, 12.5, 16.0, 20.0, 25.0)):
    op = choose_bars(As, phis=phis)
    if not op:
        return "rever"
    n, phi = op[0][0], op[0][1]
    return f"{n} φ{phi:g}"


def _armadura_corrida(M_m, h, d, c, s, larg):
    """Armadura de flexão por metro (laje/sapata) e sugestão de espaçamento."""
    f = flexao_retangular(M_m, 1.0, h, d, c, s)
    As = max(f["As"], 0.0010 * h)
    for phi in (10.0, 12.5, 16.0, 20.0):
        sp = math.floor(bar_area(phi) / As * 100) / 100
        if sp >= 0.10:
            return As, f"φ{phi:g} c/{min(sp, 0.20) * 100:.0f}"
    return As, "rever"


def _viga(M, V, bw, h, c, s, cob=0.04, negativo=True):
    d = h - cob - 0.0125
    f = flexao_retangular(M, bw, h, d, c, s)
    ct = cortante_modelo1(V, bw, d, c, s)
    est = estribos(ct["Asw_s"], ct["s_max"])
    if est["phi_mm"] is None:
        est = estribos(ct["Asw_s"], ct["s_max"], ramos=4)
    return {"As": f["As"] * 1e4, "barras": _barras(f["As"]), "estribos": est["texto"], "ok": f.get("As2", 0) == 0 and ct["ok"],
            "passos": f["passos"][-4:] + ct["passos"], "face": "superior" if negativo else "inferior"}


# ====================================================================== divisa com viga alavanca
def sapata_divisa(N1: float, N2: float, l: float, p1: tuple, p2: tuple, sigma_adm: float, c: Concrete, s: Steel,
                  folga: float = 0.025, razao: float = 2.0, viga: tuple = (0.40, 1.20), pp: float = 0.05,
                  alivio: float = 0.5, passo: float = 0.05) -> dict:
    """Pilar P1 na divisa (sapata excêntrica) ligado por viga alavanca ao pilar interno P2.

    N1, N2: cargas de SERVIÇO; l: distância entre eixos (m); p1 = (px, py) com px perpendicular à divisa;
    razao = b/a da sapata de divisa (b paralelo à divisa); viga = (bw, h); alivio: fração do alívio ΔN usada no P2
    (NBR 6122: 50 % — CONFERIR). Iteração clássica: e = a/2 − (folga + px/2); R1 = N1·l/(l − e).
    """
    px, py = p1
    R1, a = N1, 0.0
    for _ in range(100):
        A = (1 + pp) * R1 / sigma_adm
        a_new = _rnd(math.sqrt(A / razao), passo)
        e = a_new / 2 - (folga + px / 2)
        R1_new = N1 * l / (l - e)
        if abs(a_new - a) < 1e-9 and abs(R1_new - R1) < 1e-6 * N1:
            break
        a, R1 = a_new, R1_new
    b = max(_rnd((1 + pp) * R1 / (sigma_adm * a), passo), py + 0.20)
    e = a / 2 - (folga + px / 2)
    R1 = N1 * l / (l - e)
    dN = R1 - N1
    N2r = N2 - alivio * dN
    sap2 = sapata_isolada(N2r, p2[0], p2[1], sigma_adm, c, s)
    # viga alavanca: x = 0 na divisa; pilar P1 em xp1; sapata de 0 a a; P2 em xp1 + l
    xp1 = folga + px / 2
    m = Model("viga alavanca")
    pts = sorted({0.0, xp1, a, xp1 + l})
    for i, x in enumerate(pts):
        m.node(f"N{i}", x, 0.0)
    bw, hv = viga
    mat, sec = Material("C", c.Ecs_MPa * 1e3), Section.rectangle(bw, hv)
    for i in range(len(pts) - 1):
        m.element(f"E{i}", f"N{i}", f"N{i+1}", mat, sec)
        if pts[i + 1] <= a + 1e-9:
            m.load_element(f"E{i}", qy=R1 / a, system="global")
    i1, i2 = pts.index(xp1), pts.index(xp1 + l)
    m.load_node(f"N{i1}", Fy=-N1)
    m.roller(f"N{i1}")                       # reação ≈ 0 (equilíbrio exato) — só remove o mecanismo
    m.pinned(f"N{i2}")
    r = solve(m)
    R_p1 = float(r.reaction(f"N{i1}")[1])
    Mk = max(abs(r.elements[f"E{k}"].M(t)) for k in range(len(pts) - 1)
             for t in np.linspace(0, pts[k + 1] - pts[k], 21))
    Vk = max(abs(r.elements[f"E{k}"].V(t)) for k in range(len(pts) - 1)
             for t in np.linspace(0, pts[k + 1] - pts[k], 21))
    vg = _viga(GAMMA_F * Mk, GAMMA_F * Vk, bw, hv, c, s)
    # sapata de divisa: balanços transversais à viga (direção b)
    cb = (b - bw) / 2
    q = R1 / (a * b)
    h = max(_rnd(cb / 2), 0.40)              # rigidez transversal (prática; CONFERIR)
    d = h - 0.05 - 0.01
    M_m = GAMMA_F * q * cb**2 / 2
    As, sug = _armadura_corrida(M_m, h, d, c, s, a)
    passos = [Step("Excentricidade e", "a/2 − (folga + px/2)", e, "m", ""),
              Step("Reação na sapata de divisa R1", "N1·l/(l − e)", R1, "kN", "equilíbrio da viga alavanca"),
              Step("Sapata de divisa a × b", f"b/a ≈ {razao:g}; (1 + pp)·R1/σadm", a, f"× {b:.2f} m", "NBR 6122"),
              Step("σ na sapata de divisa", "R1/(a·b)", q, "kPa", f"σadm = {sigma_adm:g}"),
              Step("Alívio no pilar interno ΔN", "R1 − N1", dN, "kN", ""),
              Step("Carga de cálculo da sapata de P2", f"N2 − {alivio:g}·ΔN", N2r, "kN", "NBR 6122 — CONFERIR alívio"),
              Step("Mk / Vk máx. na viga alavanca", "modelo do motor", Mk, f"kN·m / {Vk:.1f} kN", ""),
              Step("Reação residual em P1 (controle)", "deve ser ≈ 0", R_p1, "kN", "equilíbrio"),
              Step("Armadura da viga (face superior)", "flexão; γf = 1,4", vg["As"], f"cm² → {vg['barras']}", "NBR 6118"),
              Step("Estribos da viga", "modelo I", 0.0, vg["estribos"], "17.4"),
              Step("Sapata de divisa: balanço transversal", "(b − bw)/2", cb, "m", ""),
              Step("Momento no balanço (por m)", "γf·σ·c²/2", M_m, "kN·m/m", ""),
              Step("h / armadura transversal", "h ≥ c/2 (prática)", h, f"m → {sug}", "CONFERIR")]
    ok = vg["ok"] and sap2.get("ok", False) and abs(R_p1) < 1e-6 * N1 + 1e-6 and N2r > 0
    return {"ok": bool(ok), "a": a, "b": b, "e": e, "R1": R1, "dN": dN, "N2_red": N2r, "sigma": q,
            "viga": {"bw": bw, "h": hv, "Mk": Mk, "Vk": Vk, **{k: vg[k] for k in ("As", "barras", "estribos")}},
            "h_sapata": h, "arm_sapata": sug, "As_sapata": As * 1e4, "sapata_p2": sap2, "xp1": xp1,
            "R_controle": R_p1, "passos": passos + vg["passos"]}


# ====================================================================== sapata associada
def sapata_associada(N1: float, N2: float, l: float, p1: tuple, p2: tuple, sigma_adm: float, c: Concrete, s: Steel,
                     viga: tuple = (0.50, 1.00), aba_min: float = 0.30, pp: float = 0.05, passo: float = 0.05) -> dict:
    """Sapata retangular comum a dois pilares alinhados em x, com viga de rigidez; centro na resultante (σ uniforme)."""
    Nt = N1 + N2
    xr = N2 * l / Nt                          # resultante medida do eixo de P1
    meia = max(xr + p1[0] / 2 + aba_min, l - xr + p2[0] / 2 + aba_min)
    A = 2 * _rnd(meia, passo / 2)
    B = _rnd((1 + pp) * Nt / (sigma_adm * A), passo)
    B = max(B, max(p1[1], p2[1]) + 0.20)
    x0 = xr - A / 2                           # início da sapata (coordenada a partir de P1)
    m = Model("viga de rigidez")
    pts = sorted({x0, 0.0, l, x0 + A})
    for i, x in enumerate(pts):
        m.node(f"N{i}", x, 0.0)
    bw, hv = viga
    mat, sec = Material("C", c.Ecs_MPa * 1e3), Section.rectangle(bw, hv)
    for i in range(len(pts) - 1):
        m.element(f"E{i}", f"N{i}", f"N{i+1}", mat, sec)
        m.load_element(f"E{i}", qy=Nt / A, system="global")
    i1, i2 = pts.index(0.0), pts.index(l)
    m.load_node(f"N{i1}", Fy=-N1); m.load_node(f"N{i2}", Fy=-N2)
    m.pinned(f"N{i1}"); m.roller(f"N{i2}")
    r = solve(m)
    ctrl = float(abs(r.reaction(f"N{i1}")[1]) + abs(r.reaction(f"N{i2}")[1]))   # ≈ 0: solo equilibra os pilares
    Ms = [(r.elements[f"E{k}"].M(t)) for k in range(len(pts) - 1) for t in np.linspace(0, pts[k + 1] - pts[k], 41)]
    Vk = max(abs(r.elements[f"E{k}"].V(t)) for k in range(len(pts) - 1) for t in np.linspace(0, pts[k + 1] - pts[k], 41))
    M_neg, M_pos = -min(min(Ms), 0.0), max(max(Ms), 0.0)
    # convenção do motor: M > 0 traciona a face inferior. Entre pilares (carga do solo para cima) → tração em cima.
    v_sup = _viga(GAMMA_F * max(M_neg, 1e-6), GAMMA_F * Vk, bw, hv, c, s, negativo=True)
    v_inf = _viga(GAMMA_F * max(M_pos, 1e-6), GAMMA_F * Vk, bw, hv, c, s, negativo=False)
    cb = (B - bw) / 2
    q = Nt / (A * B)
    h = max(_rnd(cb / 2), 0.40)
    d = h - 0.06
    M_m = GAMMA_F * q * cb**2 / 2
    As, sug = _armadura_corrida(M_m, h, d, c, s, A)
    passos = [Step("Posição da resultante", "N2·l/(N1 + N2), a partir de P1", xr, "m", ""),
              Step("Comprimento A (centrado na resultante)", "abas ≥ pilar/2 + aba mín.", A, "m", ""),
              Step("Largura B", "(1 + pp)·N/(σadm·A)", B, "m", "NBR 6122"),
              Step("σ no solo (uniforme)", "N/(A·B)", q, "kPa", f"σadm = {sigma_adm:g}"),
              Step("Mk negativo (entre pilares, tração em cima)", "modelo do motor", M_neg, "kN·m", ""),
              Step("Mk positivo (balanços, tração embaixo)", "modelo do motor", M_pos, "kN·m", ""),
              Step("Vk máx.", "modelo do motor", Vk, "kN", ""),
              Step("Viga: armadura superior", "γf = 1,4", v_sup["As"], f"cm² → {v_sup['barras']}", ""),
              Step("Viga: armadura inferior", "γf = 1,4", v_inf["As"], f"cm² → {v_inf['barras']}", ""),
              Step("Estribos", "modelo I", 0.0, v_sup["estribos"], "17.4"),
              Step("Balanço transversal da sapata", "(B − bw)/2", cb, "m", ""),
              Step("h / armadura transversal (por m)", "γf·σ·c²/2", M_m, f"kN·m/m; h = {h:.2f} m → {sug}", "CONFERIR")]
    ok = v_sup["ok"] and v_inf["ok"] and q <= sigma_adm * (1 + 1e-9)
    return {"ok": bool(ok), "A": A, "B": B, "x0": x0, "xr": xr, "sigma": q, "M_neg": M_neg, "M_pos": M_pos, "Vk": Vk,
            "viga": {"bw": bw, "h": hv, "sup": v_sup["barras"], "inf": v_inf["barras"], "estribos": v_sup["estribos"],
                     "As_sup": v_sup["As"], "As_inf": v_inf["As"]},
            "h_sapata": h, "arm_sapata": sug, "As_sapata": As * 1e4, "controle_reacoes": ctrl, "passos": passos}


# ====================================================================== recalque — Schmertmann (1978) com SPT
# Teixeira & Godoy (1996): E = α·K·N_SPT;  K (MPa) e α por solo — CONFERIR (Cintra, Aoki & Albiero, Fundações diretas)
TG_K = {"areia com pedregulhos": 1.10, "areia": 0.90, "areia siltosa": 0.70, "areia argilosa": 0.55,
        "silte arenoso": 0.45, "silte": 0.35, "argila arenosa": 0.30, "silte argiloso": 0.25, "argila siltosa": 0.20}
TG_ALPHA = {"areia": 3.0, "silte": 5.0, "argila": 7.0}


TG_MAPA = {"areia silto-argilosa": "areia siltosa", "areia argilo-siltosa": "areia argilosa",
           "silte areno-argiloso": "silte arenoso", "silte argilo-arenoso": "silte argiloso",
           "argila": "argila siltosa", "argila areno-siltosa": "argila arenosa", "argila silto-arenosa": "argila siltosa"}


def modulo_spt(solo: str, N: float) -> tuple:
    """E (kPa) = α·K·N; retorna (E, solo_da_tabela?)."""
    solo = " ".join(solo.lower().split())
    chave = solo if solo in TG_K else TG_MAPA.get(solo)
    if chave is None:
        raise ValueError(f"Solo '{solo}' sem correlação de Teixeira & Godoy.")
    return TG_ALPHA[solo.split()[0]] * TG_K[chave] * max(N, 1) * 1e3, solo in TG_K


def recalque_schmertmann(B: float, L: float, q: float, Df: float, spt: list, solos: list, gamma_solo: float = 18.0,
                         t_anos: float = 10.0, n_sub: int = 40) -> dict:
    """Recalque de sapata por Schmertmann, Hartman & Brown (1978), E pelo SPT (Teixeira & Godoy).

    q: tensão média aplicada (kPa); Df: profundidade de assentamento (m); spt[i], solos[i]: metro i (0–1 m...).
    Fator Iz: quadrada (L/B = 1) pico a B/2, zero a 2B, 0,1 na base; corrida (L/B ≥ 10) pico a B, zero a 4B, 0,2 na base;
    interpolação linear em L/B. C1 = 1 − 0,5·σ'0/Δσ ≥ 0,5; C2 = 1 + 0,2·log10(t/0,1).
    Sem nível d'água (γ natural) — CONFERIR.
    """
    B, L = min(B, L), max(B, L)
    f = min(max((L / B - 1) / 9, 0.0), 1.0)
    zp, z0, Iz0 = B * (0.5 + 0.5 * f), B * (2 + 2 * f), 0.1 + 0.1 * f
    s0 = gamma_solo * Df
    dq = q - s0
    if dq <= 0:
        return {"rho_mm": 0.0, "camadas": [], "passos": [Step("Δσ líquido", "q − γ·Df", dq, "kPa", "sem recalque")], "ok": True}
    Izp = 0.5 + 0.1 * math.sqrt(dq / (s0 + gamma_solo * zp))
    C1 = max(1 - 0.5 * s0 / dq, 0.5)
    C2 = 1 + 0.2 * math.log10(max(t_anos, 0.1) / 0.1)
    if Df + z0 > len(spt):
        raise ValueError(f"A sondagem precisa ir até {Df + z0:.1f} m (assentamento + {z0:.1f} m).")
    dz = z0 / n_sub
    soma, camadas, aprox = 0.0, [], False
    for k in range(n_sub):
        z = (k + 0.5) * dz
        Iz = Iz0 + (Izp - Iz0) * z / zp if z <= zp else Izp * (z0 - z) / (z0 - zp)
        i = min(int(Df + z), len(spt) - 1)
        E, ex = modulo_spt(solos[i], spt[i])
        aprox |= not ex
        soma += Iz / E * dz
        camadas.append((Df + z, Iz, E / 1e3))
    rho = C1 * C2 * dq * soma
    passos = [Step("Δσ líquido", "q − γ·Df", dq, "kPa", ""),
              Step("Profundidade do pico / de influência", "zp; z0 (função de L/B)", zp, f"m / {z0:.2f} m", "Schmertmann (1978)"),
              Step("Iz,p", "0,5 + 0,1·√(Δσ/σ'v,p)", Izp, "", ""),
              Step("C1 (embutimento)", "1 − 0,5·σ'0/Δσ ≥ 0,5", C1, "", ""),
              Step(f"C2 (fluência, t = {t_anos:g} anos)", "1 + 0,2·log(t/0,1)", C2, "", ""),
              Step("E por camada", "α·K·N_SPT", min(c[2] for c in camadas), f"a {max(c[2] for c in camadas):.0f} MPa",
                   "Teixeira & Godoy (1996) — CONFERIR"),
              Step("Recalque", "C1·C2·Δσ·Σ(Iz/E·Δz)", rho * 1e3, "mm", "")]
    return {"rho_mm": rho * 1e3, "C1": C1, "C2": C2, "Izp": Izp, "zp": zp, "z0": z0, "camadas": camadas,
            "solo_aproximado": aprox, "passos": passos, "ok": True}


# ====================================================================== bloco sobre n estacas — CEB-70
def arranjo_estacas(n: int, e: float) -> np.ndarray:
    """Arranjos usuais: 5 (quincôncio), 6 (2×3), 7 (hexágono + centro), 8 (2×4), 9 (3×3)."""
    if n == 5:
        k = e / math.sqrt(2)                         # centro–canto = e; canto–canto = e·√2
        return np.array([[0, 0], [k, k], [-k, k], [-k, -k], [k, -k]], float)
    if n == 7:
        return np.array([[0, 0]] + [[e * math.cos(t), e * math.sin(t)] for t in np.arange(6) * math.pi / 3], float)
    grids = {6: (3, 2), 8: (4, 2), 9: (3, 3), 4: (2, 2), 2: (2, 1)}
    if n not in grids:
        raise ValueError("Arranjos disponíveis: 5, 6, 7, 8 e 9 estacas.")
    nx, ny = grids[n]
    xs = (np.arange(nx) - (nx - 1) / 2) * e
    ys = (np.arange(ny) - (ny - 1) / 2) * e
    return np.array([[x, y] for y in ys for x in xs], float)


def bloco_ceb70(Nd: float, n: int, ap: float, bp: float, phi_e: float, c: Concrete, s: Steel, e: float | None = None,
                Mxd: float = 0.0, Myd: float = 0.0, Q_adm: float | None = None, borda: float = 0.15) -> dict:
    """Bloco rígido sobre n estacas pelo CEB-70: flexão na seção S1 (0,15·ap dentro da face), compressão diagonal
    no contorno do pilar e cargas nas estacas (bloco rígido). Nd, M: valores de CÁLCULO."""
    e = 3 * phi_e if e is None else e
    pos = arranjo_estacas(n, e)
    Ni = cargas_estacas(Nd, Mxd, Myd, pos)
    A = np.ptp(pos[:, 0]) + phi_e + 2 * borda
    B = np.ptp(pos[:, 1]) + phi_e + 2 * borda
    h = max(_rnd((A - ap) / 3), _rnd((B - bp) / 3), _rnd(1.2 * phi_e), 0.60)
    d = h - 0.10 - 0.05                         # estaca embutida 10 cm + cobrimento/barras
    arm, passos = {}, []
    for nome, idx, a_p, larg, Lb in (("x", 0, ap, B, A), ("y", 1, bp, A, B)):
        x1 = a_p / 2 - 0.15 * a_p
        coord = pos[:, idx]
        M = max(float(np.sum(Ni * np.maximum(coord - x1, 0))), float(np.sum(Ni * np.maximum(-coord - x1, 0))))
        c1 = (Lb - a_p) / 2
        d_ef = min(d, 1.5 * c1)
        f = flexao_retangular(M, larg, h, d_ef, c, s)
        As = max(f["As"], 0.0010 * larg * h)
        arm[nome] = {"M1d": M, "As_cm2": As * 1e4, "barras": _barras(As)}
        passos += [Step(f"M1d (S1, direção {nome})", "Σ Ri·(xi − x1), x1 = ap/2 − 0,15·ap", M, "kN·m", "CEB-70"),
                   Step(f"As direção {nome}", "flexão, bw = largura do bloco, d ≤ 1,5·c1", As * 1e4,
                        f"cm² → {arm[nome]['barras']}", "CEB-70 / NBR 6118 22.7 — CONFERIR")]
    av = 1 - c.fck / 250
    u0 = 2 * (ap + bp)
    tau = Nd / (u0 * d)
    trd2 = 0.27 * av * c.fcd
    passos = [Step("Dimensões A × B", "extensão das estacas + φ + 2·borda", A, f"× {B:.2f} m", ""),
              Step("Altura h (bloco rígido)", "h ≥ (A − ap)/3; ≥ 1,2φ; ≥ 60 cm", h, "m", "NBR 6118 22.7.1"),
              Step("Carga máx. / mín. na estaca (cálculo)", "N/n ± M·xi/Σx²", float(Ni.max()), f"/ {Ni.min():.0f} kN", "")] + passos + [
              Step("τSd no contorno do pilar", "Nd/(u0·d)", tau / 1e3, "MPa", "19.5.3.1"),
              Step("τRd2", "0,27·αv·fcd", trd2 / 1e3, "MPa", "19.5.3.1")]
    ok = tau <= trd2 and Ni.min() >= 0
    if Q_adm is not None:
        passos.append(Step("Carga máx. na estaca (serviço)", "Ni,máx/γf", float(Ni.max()) / GAMMA_F, f"kN (Qadm {Q_adm:.0f})", ""))
        ok = ok and Ni.max() / GAMMA_F <= Q_adm
    return {"ok": bool(ok), "n": n, "e": e, "A": A, "B": B, "h": h, "d": d, "N_estacas": Ni, "posicoes": pos,
            "armadura": arm, "tau_util": tau / trd2, "tracao_em_estaca": bool(Ni.min() < 0), "passos": passos}
