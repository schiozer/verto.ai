"""Laje lisa protendida (cordoalha engraxada, sem vigas) — análise por elementos finitos de placa e faixas.

Arranjo usual no Brasil: cabos concentrados em faixas sobre as linhas de pilares na direção X e distribuídos
uniformemente na direção Y (balanceamento de cargas de Lin). Os cabos distribuídos equilibram k_bal·g como carga
uniforme para cima e descarregam nas faixas; os cabos concentrados levam essas linhas de carga aos pilares.

Cargas equivalentes da protensão (caso B) aplicadas na placa MITC4 apoiada nos pilares: carga uniforme dos trechos
parabólicos, forças de desvio nas inflexões sobre os apoios e componentes verticais nas ancoragens (autoequilibradas).
Momentos integrados em faixas de pilar (0,25·ℓ de cada lado, NBR 6118:2023, 14.7.8 — CONFERIR) e faixas centrais;
hiperestático = M_B − P·e por faixa. ELU com Δσp de cabo não aderente; punção nos pilares internos com
τPd = ΣP·sen α/(u·d) dos cabos que atravessam o contorno C' (NBR 6118, 19.5.2.6 — CONFERIR).

Unidades: m, kN, kN·m, kPa.
"""
from __future__ import annotations

import math

import numpy as np

from .combos import PSI
from .materials import Concrete, Step, Steel
from .slab import puncao_pilar_interno
from .slabs_special import CORDOALHAS, GAMMA_C


def _coords(xs, c, n):
    """Coordenadas da malha numa direção: apoios, faces dos pilares e n divisões por vão (meio do vão incluído)."""
    out = set()
    for a, b in zip(xs[:-1], xs[1:]):
        f = min(c / 2, (b - a) / 4)
        for t in np.linspace(0, 1, n + 1):
            out.add(round(a + f + t * (b - a - 2 * f), 9))
        out |= {round(a, 9), round(b, 9), round((a + b) / 2, 9)}
    return np.array(sorted(out))


def _perfil(vaos, e_max):
    """Excentricidade do cabo (positiva abaixo do centroide) por vão: (e_esq, e_dir, flecha s)."""
    n = len(vaos)
    out = []
    for i in range(n):
        e1 = -e_max if i > 0 else 0.0
        e2 = -e_max if i < n - 1 else 0.0
        out.append((e1, e2, e_max - (e1 + e2) / 2))
    return out


def _ecc(x, xs, perfil):
    i = min(max(int(np.searchsorted(xs, x, side="right") - 1), 0), len(perfil) - 1)
    L = xs[i + 1] - xs[i]
    t = (x - xs[i]) / L
    e1, e2, s = perfil[i]
    return (1 - t) * e1 + t * e2 + 4 * s * t * (1 - t)


def _incl(x, xs, perfil):
    """de/dx (adimensional) no ponto x."""
    i = min(max(int(np.searchsorted(xs, x, side="right") - 1), 0), len(perfil) - 1)
    L = xs[i + 1] - xs[i]
    t = (x - xs[i]) / L
    e1, e2, s = perfil[i]
    return ((e2 - e1) + 4 * s * (1 - 2 * t)) / L


def _cargas_equivalentes(xs, perfil, P):
    """Cargas da protensão numa direção, por unidade de largura (P por unidade de largura) ou absolutas (P total):
    uniformes para cima por vão e forças nodais nos apoios (para cima positivo)."""
    w = [8 * P * s / (b - a) ** 2 for (a, b), (_, _, s) in zip(zip(xs[:-1], xs[1:]), perfil)]
    nod = np.zeros(len(xs))
    for j, x in enumerate(xs):
        # força do cabo sobre o concreto: z = −e; desvio = P·(z'dir − z'esq) = −P·(e'dir − e'esq)
        de_esq = _incl(x - 1e-9, xs, perfil) if j > 0 else None
        de_dir = _incl(x + 1e-9, xs, perfil) if j < len(xs) - 1 else None
        if de_esq is not None and de_dir is not None:
            nod[j] = -P * (de_dir - de_esq)
        elif de_dir is not None:          # ancoragem esquerda: força P ao longo do cabo, para dentro → vertical = P·z' = −P·e'
            nod[j] = -P * de_dir
        else:                             # ancoragem direita: direção (−1, −z') → vertical = −P·z' = P·e'
            nod[j] = P * de_esq
    return w, nod


def laje_lisa_protendida(vx: list, vy: list, h: float, pilar: tuple, c: Concrete, s: Steel, g_rev: float = 1.0,
                         q: float = 2.0, cordoalha: str = "12,7", perdas: float = 0.15, k_bal: float = 0.8,
                         cob_cabo: float = 0.035, uso: str = "residencial", phi_fluencia: float = 2.0,
                         div: int = 8) -> dict:
    from ..fem.mesh import Mesh2D
    from ..fem.plate import PlateModel

    vx, vy = [float(v) for v in vx], [float(v) for v in vy]
    if not vx or not vy or min(vx + vy) <= 0:
        raise ValueError("Informe os vãos em X e em Y.")
    c1, c2 = float(pilar[0]), float(pilar[1])
    xs = np.concatenate([[0.0], np.cumsum(vx)])
    ys = np.concatenate([[0.0], np.cumsum(vy)])
    Lx, Ly = float(xs[-1]), float(ys[-1])
    psi = PSI[uso]
    Ap1, fptk, fpyk = CORDOALHAS[cordoalha]
    sigpi = min(0.80 * fptk, 0.88 * fpyk)
    P1 = Ap1 * sigpi * (1 - perdas)
    g = GAMMA_C * h + g_rev
    e_max = h / 2 - cob_cabo - 0.0075
    # cabos Y (distribuídos) — passam por baixo dos X sobre os pilares: excentricidade reduzida de 1 diâmetro (1,5 cm)
    e_y = e_max - 0.015
    pf_x, pf_y = _perfil(vx, e_max), _perfil(vy, e_y)
    wb = k_bal * g
    Py_req = max(wb * L**2 / (8 * pf[2]) for L, pf in zip(vy, pf_y))           # kN/m
    esp_y = max(math.floor(P1 / Py_req * 100 / 5) * 5 / 100, 0.10)
    Py = P1 / esp_y
    trib = [((ys[j] - ys[j - 1]) / 2 if j > 0 else 0.0) + ((ys[j + 1] - ys[j]) / 2 if j < len(ys) - 1 else 0.0)
            for j in range(len(ys))]
    w_lin = [8 * Py * pf_y[min(j, len(vy) - 1)][2] / vy[min(j, len(vy) - 1)] ** 2 for j in range(len(ys))]
    nx_cabos, Px = [], []
    for j in range(len(ys)):
        carga = wb * trib[j]                         # linha de carga que os cabos Y entregam à faixa
        Preq = max(carga * L**2 / (8 * pf[2]) for L, pf in zip(vx, pf_x))
        n = max(math.ceil(Preq / P1 - 1e-9), 2)
        nx_cabos.append(n)
        Px.append(n * P1)

    # ---------------- malha
    X = _coords(xs, c1, div)
    Y = _coords(ys, c2, div)
    nxn, nyn = len(X), len(Y)
    XX, YY = np.meshgrid(X, Y)
    nodes = np.column_stack([XX.ravel(), YY.ravel()])
    el = [[j * nxn + i, j * nxn + i + 1, (j + 1) * nxn + i + 1, (j + 1) * nxn + i]
          for j in range(nyn - 1) for i in range(nxn - 1)]
    mesh = Mesh2D(nodes, np.array(el, int))
    idx = lambda i, j: j * nxn + i
    ix_ap = [int(np.argmin(abs(X - x))) for x in xs]
    iy_ap = [int(np.argmin(abs(Y - y))) for y in ys]

    def lump(coord, k):
        """Comprimento de influência do nó k de uma linha de coordenadas."""
        a = coord[k] - coord[k - 1] if k > 0 else 0.0
        b = coord[k + 1] - coord[k] if k < len(coord) - 1 else 0.0
        return (a + b) / 2

    def modelo(caso):
        pm = PlateModel(mesh, c.Ecs, 0.2, h, "laje lisa")
        for i in ix_ap:
            for j in iy_ap:
                pm.fix(idx(i, j), True)
        if caso == "G":
            pm.pressure(g)
        elif caso == "Q":
            pm.pressure(q)
        else:
            cen = mesh.nodes[mesh.elems].mean(axis=1)
            # cabos Y distribuídos: uniforme por vão (para cima) e desvios/ancoragens ao longo das linhas y = ys[j]
            # (pressure: positivo para baixo → −w para cima)
            wy, ny_ = _cargas_equivalentes(ys, pf_y, Py)
            for k in range(len(vy)):
                els = np.flatnonzero((cen[:, 1] > ys[k]) & (cen[:, 1] < ys[k + 1]))
                pm.pressure(-wy[k], els)
            for j, Fy in enumerate(ny_):
                for i in range(nxn):
                    pm.F[3 * idx(i, iy_ap[j])] += Fy * lump(X, i)
            # cabos X concentrados nas linhas de pilares: carga uniforme ao longo da linha e desvios nos pilares
            for j in range(len(ys)):
                wx, nxF = _cargas_equivalentes(xs, pf_x, Px[j])
                for i in range(nxn):          # carga uniforme do trecho parabólico, concentrada na linha (por nó)
                    a = (X[i] - X[i - 1]) / 2 if i > 0 else 0.0
                    b = (X[i + 1] - X[i]) / 2 if i < nxn - 1 else 0.0
                    ka = min(int(np.searchsorted(xs, X[i] - 1e-9, side="right") - 1), len(vx) - 1)
                    kb = min(int(np.searchsorted(xs, X[i] + 1e-9, side="right") - 1), len(vx) - 1)
                    pm.F[3 * idx(i, iy_ap[j])] += wx[ka] * a + wx[kb] * b
                for i, F in zip(ix_ap, nxF):
                    pm.F[3 * idx(i, iy_ap[j])] += F
        return pm.solve()

    R = {k: modelo(k) for k in ("G", "Q", "B")}
    nod = {k: r.nodal() for k, r in R.items()}

    def campo(k, comp):
        return nod[k][comp].reshape(nyn, nxn)

    # ---------------- faixas e seções
    def faixas(coord_ap, outro_vaos, k_linha):
        """Limites [a, b] da faixa de pilar e das faixas centrais vizinhas, na direção transversal."""
        out = []
        n = len(coord_ap)
        for j in range(n):
            esq = 0.25 * min(outro_vaos[j - 1], k_linha) if j > 0 else 0.0
            dir_ = 0.25 * min(outro_vaos[j], k_linha) if j < n - 1 else 0.0
            out.append((coord_ap[j] - esq, coord_ap[j] + dir_))
        return out

    def integra(field, ao_longo, a, b):
        t = np.linspace(a, b, 41)
        return float(np.trapezoid(np.interp(t, ao_longo, field), t)) if b > a else 0.0

    Ec = c.Ecs
    fct = c.fctk_inf_MPa * 1e3
    sig, lam = c.sigma_rect, c.lam
    Lh = max(vx + vy) / h
    secoes, ok = [], True
    for dirc in ("X", "Y"):
        ap_l, ap_t = (xs, ys) if dirc == "X" else (ys, xs)
        coord_l, coord_t = (X, Y) if dirc == "X" else (Y, X)
        vaos_l, vaos_t = (vx, vy) if dirc == "X" else (vy, vx)
        comp = "mx" if dirc == "X" else "my"
        pf = pf_x if dirc == "X" else pf_y
        e_d = e_max if dirc == "X" else e_y
        for j in range(len(ap_t)):
            fr0 = (ap_t[j] - ap_t[j - 1]) / 2 if j > 0 else 0.0
            fr1 = (ap_t[j + 1] - ap_t[j]) / 2 if j < len(ap_t) - 1 else 0.0
            b_fr = fr0 + fr1
            P_fr = Px[j] if dirc == "X" else Py * b_fr
            Pm = P_fr / (b_fr * h)                                  # pré-compressão média do pórtico
            for i_v, Lv in enumerate(vaos_l):
                fp = faixas(ap_t, vaos_t, Lv)[j]
                tiras = {"pilar": [(fp[0], fp[1])], "central": [(ap_t[j] - fr0, fp[0]), (fp[1], ap_t[j] + fr1)]}
                a0, a1 = ap_l[i_v], ap_l[i_v + 1]
                cf = (c1 if dirc == "X" else c2) / 2
                for nome_s, xsec, sinal in (("face esq.", a0 + cf, -1), ("meio", (a0 + a1) / 2, 1), ("face dir.", a1 - cf, -1)):
                    externo = (nome_s == "face esq." and i_v == 0) or (nome_s == "face dir." and i_v == len(vaos_l) - 1)
                    k_l = int(np.argmin(abs(coord_l - xsec)))
                    linhas = {cs: (campo(cs, comp)[:, k_l] if dirc == "X" else campo(cs, comp)[k_l, :]) for cs in ("G", "Q", "B")}
                    e = _ecc(xsec, ap_l, pf)
                    MB_fr = integra(linhas["B"], coord_t, ap_t[j] - fr0, ap_t[j] + fr1)
                    Mhip_fr = MB_fr - (-P_fr * e)
                    for tipo, trechos in tiras.items():
                        bt = sum(tb - ta for ta, tb in trechos)
                        if bt < 1e-6:
                            continue
                        Ms = {cs: sum(integra(linhas[cs], coord_t, ta, tb) for ta, tb in trechos) for cs in ("G", "Q", "B")}
                        if dirc == "X":
                            P_tira = Px[j] if tipo == "pilar" else 0.0
                        else:
                            P_tira = Py * bt
                        Ap = P_tira / P1 * Ap1
                        M1 = -P_tira * e
                        Mhip = Mhip_fr * bt / b_fr                          # hiperestático do pórtico, pela largura
                        W_ = bt * h**2 / 6
                        tens = lambda M: (-Pm - M / W_, -Pm + M / W_)
                        Mfr = Ms["G"] + psi[1] * Ms["Q"] + Ms["B"]
                        Mqp = Ms["G"] + psi[2] * Ms["Q"] + Ms["B"]
                        tr = max(tens(Mfr))
                        cp = -min(tens(Mqp))
                        cands = [1.4 * (Ms["G"] + Ms["Q"]) + gp * Mhip for gp in (0.9, 1.2)]
                        Md = max(cands) if sinal > 0 else min(cands)
                        Md_abs = max(Md, 0.0) if sinal > 0 else max(-Md, 0.0)
                        dp = h / 2 + e_d
                        d = h - 0.03
                        if Ap > 0:
                            rho_p = Ap / (bt * dp)
                            dsp = min(70e3 + c.fck * 1e3 / (100 * rho_p), 420e3) if Lh <= 35 else min(70e3 + c.fck * 1e3 / (300 * rho_p), 210e3)
                            sig_p = min(P_tira / Ap + dsp, fpyk) / 1.15
                        else:
                            sig_p = 0.0
                        As = 0.0
                        for _ in range(2000):
                            x = (Ap * sig_p + As * s.fyd) / (sig * bt * lam)
                            Mr = Ap * sig_p * (dp - lam * x / 2) + As * s.fyd * (d - lam * x / 2)
                            if Mr >= Md_abs:
                                break
                            As += 0.05e-4 * bt
                        if sinal < 0 and not externo and tipo == "pilar":
                            As = max(As, 0.00075 * h * Lv)     # laje lisa: As ≥ 0,00075·h·ℓ sobre os pilares (19.3.3.2 — CONFERIR)
                        if sinal > 0:
                            As = max(As, max(0.0015 - 0.5 * Ap / (bt * h), 0.00075) * bt * h)      # 19.3.3.2 — CONFERIR
                        ok_s = tr <= fct and cp <= 0.6 * c.fck * 1e3 and x <= 0.45 * d
                        ok &= ok_s
                        secoes.append({"dir": dirc, "linha": j + 1, "vao": i_v + 1, "secao": nome_s, "faixa": tipo,
                                       "largura": bt, "MG": Ms["G"], "MQ": Ms["Q"], "MB": Ms["B"], "M1": M1, "Mhip": Mhip,
                                       "Md": Md, "cabos": P_tira / P1, "sig_t": tr / 1e3, "sig_c": cp / 1e3,
                                       "As_cm2": As * 1e4, "As_cm2_m": As * 1e4 / bt, "ok": bool(ok_s)})

    # ---------------- punção nos pilares internos
    puncao = []
    for ii, i in enumerate(ix_ap):
        for jj, j in enumerate(iy_ap):
            nn = idx(i, j)
            RG, RQ, RB = (float(R[k].R[3 * nn]) for k in ("G", "Q", "B"))
            interno = 0 < ii < len(xs) - 1 and 0 < jj < len(ys) - 1
            item = {"pilar": f"P{ii + 1}.{jj + 1}", "x": float(xs[ii]), "y": float(ys[jj]), "RG": RG, "RQ": RQ, "RB": RB,
                    "interno": interno}
            if interno:
                d = h - 0.03 - 0.01
                Fsd = 1.4 * (RG + RQ)
                sx = abs(_incl(xs[ii] + c1 / 2 + 2 * d, xs, pf_x))
                sy = abs(_incl(ys[jj] + c2 / 2 + 2 * d, ys, pf_y))
                n_y = (c1 + 4 * d) / esp_y
                Pv = 2 * (nx_cabos[jj] * P1 * sx / math.hypot(1, sx) + n_y * P1 * sy / math.hypot(1, sy))
                u1 = 2 * (c1 + c2) + 4 * math.pi * d
                As_x = max((sec["As_cm2_m"] for sec in secoes if sec["dir"] == "X" and sec["linha"] == jj + 1
                            and sec["faixa"] == "pilar" and sec["secao"] != "meio"), default=0) * 1e-4
                As_y = max((sec["As_cm2_m"] for sec in secoes if sec["dir"] == "Y" and sec["linha"] == ii + 1
                            and sec["faixa"] == "pilar" and sec["secao"] != "meio"), default=0) * 1e-4
                sig_cp = (Px[jj] / (trib[jj] * h) + Py / h) / 2
                pr = puncao_pilar_interno(max(Fsd - 0.9 * Pv, 0.0), c1, c2, d, min(As_x / d, 0.02), min(As_y / d, 0.02), c,
                                          sigma_cp=sig_cp)
                item.update({"Fsd": Fsd, "Pv": Pv, "Fsd_ef": max(Fsd - 0.9 * Pv, 0.0), "util": pr["utilizacao"], "ok": pr["ok"],
                             "passos": pr["passos"] + [Step("Componente vertical dos cabos em C'", "Σ P·sen α (2 lados, 2 direções)", Pv, "kN", "19.5.2.6 — CONFERIR"),
                                                       Step("Fsd efetivo", "1,4·(G + Q) − 0,9·ΣP·sen α", max(Fsd - 0.9 * Pv, 0.0), "kN", "")]})
                ok &= bool(pr["ok"])
            puncao.append(item)

    # ---------------- flecha
    w = lambda k: R[k].deflection
    a_el = float(np.max(w("G") + psi[2] * w("Q") + w("B")))
    a_tot = a_el * (1 + phi_fluencia)
    lim = max(vx + vy) / 250
    ok &= a_tot <= lim
    soma_B = float(sum(R["B"].R[3 * idx(i, j)] for i in ix_ap for j in iy_ap))
    Pm_x = max(Px[j] / (trib[j] * h) for j in range(len(ys))) / 1e3
    Pm_y = Py / h / 1e3
    ok &= 0.8 <= min(Pm_x, Pm_y) and max(Pm_x, Pm_y) <= 3.5
    passos = [Step("σpi", "mín(0,80·fptk; 0,88·fpyk)", sigpi / 1e3, "MPa", "9.6.1.2.1 — CONFERIR"),
              Step("P∞ por cordoalha", f"Ap·σpi·(1 − {perdas:.0%})", P1, "kN", "perdas estimadas — CONFERIR"),
              Step("Carga permanente g / balanceada", f"{k_bal:.0%} de g", g, f"/ {wb:.2f} kN/m²", "balanceamento de cargas"),
              Step("Cabos Y distribuídos", "P = k·g·L²/(8f)", 1 / esp_y, f"cordoalhas/m (1 a cada {esp_y * 100:.0f} cm)", ""),
              Step("Cabos X por faixa de pilares", "linha de carga k·g·ℓ_trib", max(nx_cabos), f"cordoalhas (máx.; {', '.join(map(str, nx_cabos))})", ""),
              Step("Pré-compressão média X / Y", "P/A", Pm_x, f"/ {Pm_y:.2f} MPa (usual 0,8 a 3,5)", "CONFERIR"),
              Step("Controle: soma das reações do caso B", "cargas da protensão autoequilibradas", soma_B, "kN", "≈ 0"),
              Step("Flecha total (carga líquida)", f"a_el·(1 + φ), φ = {phi_fluencia:g}", a_tot * 1e3, f"mm (L/250 = {lim * 1e3:.1f})", "13.3")]
    # resumo por direção
    pior = lambda chave: max(secoes, key=lambda s_: s_[chave])
    passos += [Step("Tração máx. em serviço (frequente)", f"{pior('sig_t')['dir']} linha {pior('sig_t')['linha']} vão {pior('sig_t')['vao']} {pior('sig_t')['secao']} ({pior('sig_t')['faixa']})",
                    pior("sig_t")["sig_t"], f"MPa (fctk,inf = {fct / 1e3:.2f})", "13.4 — CONFERIR"),
               Step("Compressão máx. (quase permanente)", "−P/A ± M/W", pior("sig_c")["sig_c"], f"MPa (0,6·fck = {0.6 * c.fck:.1f})", "CONFERIR")]
    return {"ok": bool(ok), "secoes": secoes, "puncao": puncao, "esp_y": esp_y, "n_y_m": 1 / esp_y, "nx_cabos": nx_cabos,
            "Px": Px, "Py": Py, "Pm_x": Pm_x, "Pm_y": Pm_y, "g": g, "wb": wb, "flecha": a_tot * 1e3, "flecha_lim": lim * 1e3,
            "xs": xs.tolist(), "ys": ys.tolist(), "soma_B": soma_B, "e_max": e_max,
            "mapa": {"x": X.tolist(), "y": Y.tolist(), "flecha": ((w("G") + psi[2] * w("Q") + w("B")) * 1e3 * (1 + phi_fluencia)).reshape(nyn, nxn).tolist()},
            "passos": passos}
