"""Detalhamento de vigas contínuas de concreto armado — ABNT NBR 6118:2023.

Ancoragem (9.3 e 9.4), decalagem do diagrama (17.4.2.2), cobertura do diagrama e corte das barras (18.3.2.3),
armadura nos apoios (18.3.2.4), traspasse (9.5), armadura de pele (17.3.5.2.3) e quadro de ferros.

Unidades: m, kN, kN·m; diâmetros em mm; áreas em m².
Valores marcados CONFERIR estão listados em REVISAO_NORMATIVA.md (seção 14).
"""
from __future__ import annotations

import math

import numpy as np

from .beam import cortante_modelo1, estribos, flexao_retangular
from .materials import Concrete, Step, Steel, bar_area

BARRA_COMERCIAL = 12.0
RHO_ACO = 7850.0


# ------------------------------------------------------------------ ancoragem
def ancoragem(phi_mm: float, c: Concrete, s: Steel, boa: bool = True) -> dict:
    """fbd = η1·η2·η3·fctd (9.3.2.1); lb = φ/4·fyd/fbd ≥ 25φ (9.4.2.4)."""
    phi = phi_mm / 1000
    eta2 = 1.0 if boa else 0.7
    eta3 = 1.0 if phi_mm <= 32 else (132 - phi_mm) / 100
    fbd = s.eta1 * eta2 * eta3 * c.fctd
    lb = max(phi / 4 * s.fyd / fbd, 25 * phi)
    return {"fbd": fbd, "lb": lb, "eta2": eta2, "lb_min": max(0.3 * lb, 10 * phi, 0.10)}


def lb_necessario(anc: dict, As_calc: float, As_ef: float, alpha: float = 1.0) -> float:
    """lb,nec = α·lb·As,calc/As,ef ≥ lb,mín (9.4.2.5)."""
    return max(alpha * anc["lb"] * As_calc / As_ef, anc["lb_min"])


def gancho(phi_mm: float) -> dict:
    """Gancho a 90° de barra CA-50 (9.4.2.3): pino 5φ (φ < 20) ou 8φ; ponta reta 8φ."""
    phi = phi_mm / 1000
    D = (5 if phi_mm < 20 else 8) * phi
    return {"D": D, "ponta": 8 * phi, "r": D / 2, "dobra": math.pi / 2 * (D + phi) / 2}


def traspasse(phi_mm: float, c: Concrete, s: Steel, boa: bool, As_calc: float, As_ef: float,
              pct: float = 100.0) -> float:
    """l0t = α0t·lb,nec ≥ máx(0,3·α0t·lb; 15φ; 20 cm) (9.5.2.2, tabela 9.4)."""
    a0t = 1.2 if pct <= 20 else 1.4 if pct <= 25 else 1.6 if pct <= 33 else 1.8 if pct <= 50 else 2.0
    anc = ancoragem(phi_mm, c, s, boa)
    return max(a0t * lb_necessario(anc, As_calc, As_ef), 0.3 * a0t * anc["lb"], 15 * phi_mm / 1000, 0.20)


def decalagem(Vsd_max: float, Vc: float, d: float) -> float:
    """al = d·Vsd/(2·(Vsd − Vc)), com 0,5d ≤ al ≤ d — modelo de cálculo I, estribos a 90° (17.4.2.2c)."""
    if Vsd_max <= Vc:
        return d
    return min(max(d * Vsd_max / (2 * (Vsd_max - Vc)), 0.5 * d), d)


def momento_resistente(As: float, bw: float, d: float, c: Concrete, s: Steel) -> float:
    """MRd de seção retangular com armadura simples (bloco retangular)."""
    if As <= 0:
        return 0.0
    x = min(As * s.fyd / (c.sigma_rect * c.lam * bw), c.xd_lim * d)
    return c.sigma_rect * bw * c.lam * x * (d - c.lam * x / 2)


def por_camada(bw: float, cob: float, phi_mm: float, phi_t_mm: float = 6.3, d_agreg: float = 0.019) -> int:
    """Barras por camada com espaçamento livre horizontal ≥ máx(2 cm; φ; 1,2·dmáx) (18.3.2.2)."""
    f = phi_mm / 1000
    ah = max(0.02, f, 1.2 * d_agreg)
    return max(int((bw - 2 * cob - 2 * phi_t_mm / 1000 + ah) // (f + ah)), 1)


def _d_real(n, phi_mm, bw, h, cob, phi_t_mm):
    """Altura útil pelo centro de gravidade das camadas (av = 2 cm ou φ)."""
    f = phi_mm / 1000
    m = max(por_camada(bw, cob, phi_mm, phi_t_mm), 2)
    av = max(0.02, f)
    soma, resto, k = 0.0, n, 0
    while resto > 0:
        q = min(m, resto)
        soma += q * (cob + phi_t_mm / 1000 + f / 2 + k * (f + av))
        resto -= q
        k += 1
    return h - soma / n, k


def escolher_barras(M: float, bw, h, cob, c, s, phi_t_mm, phis=(10.0, 12.5, 16.0, 20.0, 25.0), n_min: int = 2) -> dict:
    """n × φ que resiste a M com a altura útil real das camadas; prefere menos camadas e menor área."""
    melhor = None
    for phi in phis:
        n = n_min
        while n <= 16:
            d, camadas = _d_real(n, phi, bw, h, cob, phi_t_mm)
            f = flexao_retangular(M, bw, h, d, c, s) if M > 0 else None
            Anec = f["As"] if f else 0.0015 * bw * h
            if f and f["As2"] > 0:
                n += 1
                continue
            if n * bar_area(phi) >= Anec - 1e-12:
                cand = (camadas, n * bar_area(phi), n, phi, d, Anec)
                if camadas <= 3 and (melhor is None or cand[:2] < melhor[:2]):
                    melhor = cand
                break
            n += 1
    if melhor is None:
        raise ValueError(f"Armadura para M = {M:.0f} kN·m não cabe na seção {bw*100:.0f}×{h*100:.0f}: aumente a seção.")
    camadas, As_ef, n, phi, d, Anec = melhor
    return {"n": n, "phi": phi, "As_ef": As_ef, "As_nec": Anec, "d": d, "camadas": camadas}


def _extensao(x, M_dec, M_cont, M_pico, i_pico, passo, lb_nec, phi_mm):
    """Fim de um grupo de barras cortadas, de um lado do pico (18.3.2.3.1).

    A = ponto mais afastado em que a solicitação decalada ainda é a máxima; B = ponto a partir do qual as barras
    restantes bastam. A barra termina em max(A + lb,nec; B + 10φ).
    """
    n = len(x)
    iA, iB, i = i_pico, i_pico, i_pico
    while 0 <= i < n and M_dec[i] > 1e-9:
        if M_dec[i] >= 0.999 * M_pico:
            iA = i
        if M_dec[i] > M_cont:
            iB = i
        i += passo
    return x[iA] + passo * lb_nec, x[iB] + passo * 10 * phi_mm / 1000


def _decalar(x, M, al):
    """Envoltória deslocada de al para os dois lados (17.4.2.2c)."""
    x, M = np.asarray(x, float), np.asarray(M, float)
    if len(x) > 2 and np.allclose(np.diff(x), x[1] - x[0]):        # malha uniforme: máximo em janela deslizante
        w = int(math.floor(al / (x[1] - x[0]) + 1e-6))
        if w <= 0:
            return M.copy()
        pad = np.concatenate([np.full(w, -np.inf), M, np.full(w, -np.inf)])
        return np.lib.stride_tricks.sliding_window_view(pad, 2 * w + 1).max(axis=1)
    return np.array([M[(x >= xi - al - 1e-9) & (x <= xi + al + 1e-9)].max() for xi in x])


def detalhar_viga(x, Mmax, Mmin, vaos, Vd_faces, bw: float, h: float, cob: float, c: Concrete, s: Steel,
                  apoios_larg=None, engaste=(False, False), phi_t_mm: float = 6.3) -> dict:
    """Detalha uma viga contínua a partir da envoltória de cálculo.

    x, Mmax, Mmin: abscissas [m] e envoltória de Md [kN·m] (positivo traciona embaixo), eixo a eixo.
    vaos: comprimentos entre eixos; Vd_faces: lista (V à esquerda, V à direita) por vão, em módulo [kN].
    apoios_larg: largura de cada apoio na direção da viga [m]; engaste: (esquerdo, direito).
    """
    vaos = [float(v) for v in vaos]
    n = len(vaos)
    ap = np.concatenate([[0.0], np.cumsum(vaos)])
    larg = [float(v) for v in (apoios_larg or [0.2] * (n + 1))]
    if len(larg) != n + 1:
        raise ValueError("Informe uma largura para cada apoio.")
    L = float(ap[-1])
    xf = np.linspace(0.0, L, int(round(L / 0.01)) + 1)
    x, Mmax, Mmin = np.asarray(x, float), np.asarray(Mmax, float), np.asarray(Mmin, float)
    Mp = np.maximum(np.interp(xf, x, Mmax), 0.0)
    Mn = np.maximum(-np.interp(xf, x, Mmin), 0.0)

    d_ref = h - cob - phi_t_mm / 1000 - 0.008
    Vmax = max(max(v) for v in Vd_faces)
    ct = cortante_modelo1(Vmax, bw, d_ref, c, s)
    al = max(decalagem(max(v), ct["Vc"], d_ref) for v in Vd_faces)     # vão menos solicitado dá o maior al
    Mp_dec, Mn_dec = _decalar(xf, Mp, al), _decalar(xf, Mn, al)
    boa_sup = False if h > 0.30 else True      # 9.3.1: armadura superior em viga com h > 30 cm → má aderência
    posicoes, avisos, passos = [], [], []
    passos += [Step("d de referência", "h − c − φt − 0,8 cm", d_ref, "m", ""),
               Step("Decalagem al", "d·Vsd/(2·(Vsd − Vc)); 0,5d ≤ al ≤ d", al, "m", "17.4.2.2c")]
    ok = bool(ct["ok"])

    def novo(tipo, face, n_b, phi, x0, x1, g0=0.0, g1=0.0, camada=1, local=""):
        gk = gancho(phi)
        ext = sum((gk["dobra"] + gk["ponta"]) for g in (g0, g1) if g > 0)
        comp = (x1 - x0) + ext
        p = {"pos": f"N{len(posicoes) + 1}", "tipo": tipo, "face": face, "n": int(n_b), "phi": float(phi),
             "x0": float(x0), "x1": float(x1), "gancho_esq": float(g0), "gancho_dir": float(g1),
             "camada": camada, "local": local, "comp": float(math.ceil(comp * 100 - 1e-6) / 100)}
        if p["comp"] > BARRA_COMERCIAL:
            avisos.append(f"{p['pos']}: {p['comp']:.2f} m excede a barra comercial de {BARRA_COMERCIAL:g} m — "
                          f"prever emenda por traspasse de {traspasse(phi, c, s, face == 'inf' or boa_sup, 1, 1)*100:.0f} cm "
                          "fora das regiões de momento máximo.")
        posicoes.append(p)
        return p

    # ---------------------------------------------------------- armadura positiva por vão
    vaos_out = []
    for i, Lv in enumerate(vaos):
        m = (xf >= ap[i] - 1e-9) & (xf <= ap[i + 1] + 1e-9)
        idx = np.where(m)[0]
        Mpico = float(Mp[idx].max())
        arr = escolher_barras(Mpico, bw, h, cob, c, s, phi_t_mm)
        nb, phi = arr["n"], arr["phi"]
        # barras que vão até os apoios: ≥ 1/3 (apoio com momento nulo ou pequeno) ou 1/4 (18.3.2.4.1)
        Mneg_ap = min(float(np.interp(ap[i], xf, Mn)), float(np.interp(ap[i + 1], xf, Mn)))
        frac = 0.25 if Mneg_ap > 0.5 * Mpico else 1 / 3
        n_cont = max(2, math.ceil(nb * frac - 1e-9), math.ceil(nb / 2))
        n_cont = min(n_cont, nb)
        n_cort = nb - n_cont
        # extremos das barras contínuas
        ends = []
        for lado, j in ((0, i), (1, i + 1)):
            sinal = -1 if lado == 0 else 1
            face = ap[j] - sinal * larg[j] / 2
            extremo = (j == 0 or j == n)
            gk = gancho(phi)
            if extremo:
                eng = engaste[0] if j == 0 else engaste[1]
                anc = ancoragem(phi, c, s, True)
                V = Vd_faces[i][lado]
                F = al / d_ref * V
                As_anc = F / s.fyd
                if not eng:
                    As_anc = max(As_anc, arr["As_nec"] / 3)
                disp = larg[j] - cob
                alfa = 0.7 if cob >= 3 * phi / 1000 else 1.0
                lbn = lb_necessario(anc, As_anc, n_cont * bar_area(phi), alfa)
                lmin = max(gk["r"] + 5.5 * phi / 1000, 0.06)
                ponta = face + sinal * disp
                As_grampo = 0.0
                if disp < lmin - 1e-9:
                    ok = False
                    avisos.append(f"Apoio A{j}: largura {larg[j]*100:.0f} cm insuficiente para ancorar φ{phi:g} "
                                  f"(mínimo {(lmin + cob)*100:.0f} cm). Aumente o apoio ou reduza a bitola.")
                elif lbn > disp:
                    As_grampo = max(alfa * anc["lb"] * As_anc / disp - n_cont * bar_area(phi), 0.0)
                    if As_grampo > 0:
                        n_g = math.ceil(As_grampo / (2 * bar_area(8.0)))
                        g_len = disp + lb_necessario(anc, As_anc, n_cont * bar_area(phi))
                        x_g = sorted([ponta, ponta - sinal * g_len])
                        p = novo("grampo", "inf", n_g, 8.0, x_g[0], x_g[1], camada=2, local=f"A{j}")
                        p["comp"] = float(math.ceil((2 * g_len + 0.10) * 100) / 100)      # grampo em U
                        avisos.append(f"Apoio A{j}: ancoragem reta não cabe — {n_g} grampo(s) φ8 em U.")
                passos += [Step(f"A{j}: força a ancorar", "al/d·Vd", F, "kN", "18.3.2.4"),
                           Step(f"A{j}: lb,nec / disponível", "α·lb·As,anc/As,ef ≥ lb,mín", lbn, f"m / {disp:.2f} m", "9.4.2.5")]
                ends.append((ponta, gk["ponta"]))
            else:
                ends.append((face + sinal * max(10 * phi / 1000, 0.06), 0.0))
                if float(np.interp(ap[j], xf, Mp)) > 1e-6:
                    avisos.append(f"Apoio A{j}: há momento positivo no apoio — emendar a armadura inferior por traspasse.")
        novo("positiva", "inf", n_cont, phi, ends[0][0], ends[1][0], ends[0][1], ends[1][1], 1, f"V{i+1}")
        if n_cort:
            ip = int(idx[np.argmax(Mp[idx])])
            M_cont = momento_resistente(n_cont * bar_area(phi), bw, arr["d"], c, s)
            anc = ancoragem(phi, c, s, True)
            lbn = lb_necessario(anc, arr["As_nec"], arr["As_ef"])
            # a decalagem não atravessa o apoio: usa só os momentos positivos deste vão
            local = _decalar(xf[idx], Mp[idx], al)
            Mpd = np.zeros_like(xf); Mpd[idx] = local
            pico = float(local.max())
            a0, b0 = _extensao(xf, Mpd, M_cont, pico, ip, -1, lbn, phi)
            a1, b1 = _extensao(xf, Mpd, M_cont, pico, ip, +1, lbn, phi)
            lim0, lim1 = ends[0][0], ends[1][0]
            x0, x1 = max(min(a0, b0), lim0), min(max(a1, b1), lim1)
            novo("positiva", "inf", n_cort, phi, x0, x1, 0.0, 0.0, min(arr["camadas"], 2), f"V{i+1}")
        vaos_out.append({"vao": f"V{i+1}", "Md": Mpico, "n": nb, "phi": phi, "n_cont": n_cont, "d": arr["d"],
                         "camadas": arr["camadas"], "As_nec": arr["As_nec"], "As_ef": arr["As_ef"]})

    # ---------------------------------------------------------- armadura negativa por apoio
    apoios_out = []
    for j in range(n + 1):
        meia = larg[j] / 2
        reg = np.where((xf >= ap[j] - meia - 1e-9) & (xf <= ap[j] + meia + 1e-9))[0]
        Mpico = float(Mn[reg].max())
        extremo = (j == 0 or j == n)
        eng = extremo and (engaste[0] if j == 0 else engaste[1])
        if Mpico <= 1e-3 or (extremo and not eng):
            continue
        arr = escolher_barras(Mpico, bw, h, cob, c, s, phi_t_mm)
        nb, phi = arr["n"], arr["phi"]
        anc = ancoragem(phi, c, s, boa_sup)
        lbn = lb_necessario(anc, arr["As_nec"], arr["As_ef"])
        viz = np.zeros_like(xf)
        ini = ap[j - 1] if j > 0 else 0.0
        fim = ap[j + 1] if j < n else L
        trecho = np.where((xf >= ini - 1e-9) & (xf <= fim + 1e-9))[0]
        viz[trecho] = _decalar(xf[trecho], Mn[trecho], al)
        ip = int(reg[np.argmax(Mn[reg])])
        pico = float(viz.max())
        n_long = max(2, math.ceil(nb / 2))
        grupos = [(n_long, 0.0, nb)]                                      # (barras, momento das restantes, total)
        if nb - n_long > 0:
            grupos = [(n_long, 0.0, nb), (nb - n_long, momento_resistente(n_long * bar_area(phi), bw, arr["d"], c, s), nb)]
        for k, (qt, M_rest, _) in enumerate(grupos):
            lados = []
            for passo in (-1, 1):
                a, b = _extensao(xf, viz, M_rest, pico, ip, passo, lbn, phi)
                lados.append(min(a, b) if passo < 0 else max(a, b))
            x0, x1 = lados
            g0 = g1 = 0.0
            gk = gancho(phi)
            if j == 0:
                x0, g0 = -meia + cob, gk["ponta"]
            if j == n:
                x1, g1 = L + meia - cob, gk["ponta"]
            if extremo and larg[j] - cob < max(gk["r"] + 5.5 * phi / 1000, 0.06):
                ok = False
                avisos.append(f"Apoio A{j}: largura insuficiente para o gancho da armadura negativa φ{phi:g}.")
            novo("negativa", "sup", qt, phi, max(x0, -larg[0] / 2 + cob), min(x1, L + larg[-1] / 2 - cob), g0, g1,
                 1 if k == 0 else min(arr["camadas"], 2), f"A{j}")
        apoios_out.append({"apoio": f"A{j}", "Md": -Mpico, "n": nb, "phi": phi, "d": arr["d"], "camadas": arr["camadas"],
                           "As_nec": arr["As_nec"], "As_ef": arr["As_ef"]})

    # ---------------------------------------------------------- porta-estribos, pele e estribos
    xi, xfim = -larg[0] / 2 + cob, L + larg[-1] / 2 - cob
    novo("porta-estribo", "sup", 2, 8.0, xi, xfim, local="viga")
    if h > 0.60:
        Ap = 0.0010 * bw * h
        nf = max(math.ceil(Ap / bar_area(8.0)), math.ceil((h - 2 * cob) / 0.20) - 1)
        novo("pele", "lateral", 2 * nf, 8.0, xi, xfim, local="viga")
        passos.append(Step("Armadura de pele por face", "0,10 %·Ac,alma, espaçamento ≤ 20 cm", Ap * 1e4, "cm²", "17.3.5.2.3"))

    estribos_out = []
    r_est = 3 * phi_t_mm / 1000 / 2
    for i, Lv in enumerate(vaos):
        V = max(Vd_faces[i])
        cti = cortante_modelo1(V, bw, d_ref, c, s)
        est = estribos(cti["Asw_s"], cti["s_max"])
        ok &= bool(cti["ok"]) and est["phi_mm"] is not None
        if est["phi_mm"] is None:
            avisos.append(f"V{i+1}: estribos muito densos — aumente a seção.")
            continue
        livre = Lv - larg[i] / 2 - larg[i + 1] / 2
        qt = math.ceil(livre / est["s_m"]) + 1
        f = est["phi_mm"] / 1000
        comp = math.ceil((2 * (bw - 2 * cob) + 2 * (h - 2 * cob) + 2 * max(5 * f, 0.05)) * 100) / 100
        estribos_out.append({"pos": f"N{len(posicoes) + len(estribos_out) + 1}", "vao": f"V{i+1}", "n": qt,
                             "phi": est["phi_mm"], "s": est["s_m"], "comp": comp, "x0": float(ap[i] + larg[i] / 2),
                             "x1": float(ap[i + 1] - larg[i + 1] / 2), "texto": est["texto"]})
    if any(v["camadas"] > 1 for v in vaos_out + apoios_out):
        avisos.append("Há armadura em mais de uma camada (altura útil real já considerada no dimensionamento).")

    # ---------------------------------------------------------- quadro de ferros
    quadro = [{"pos": p["pos"], "phi": p["phi"], "quant": p["n"], "comp": p["comp"]} for p in posicoes]
    quadro += [{"pos": e["pos"], "phi": e["phi"], "quant": e["n"], "comp": e["comp"]} for e in estribos_out]
    resumo = {}
    for q in quadro:
        q["total"] = q["quant"] * q["comp"]
        q["peso"] = q["total"] * bar_area(q["phi"]) * RHO_ACO
        resumo[q["phi"]] = resumo.get(q["phi"], 0.0) + q["peso"]
    volume = bw * h * (L + larg[0] / 2 + larg[-1] / 2)
    peso = sum(resumo.values())
    passos += [Step("Peso de aço (sem perdas)", "Σ comprimento × massa linear", peso, "kg", ""),
               Step("Taxa de aço", "peso / volume de concreto", peso / volume, "kg/m³", "")]
    return {"ok": bool(ok), "al": al, "posicoes": posicoes, "estribos": estribos_out, "quadro": quadro,
            "resumo_peso": resumo, "peso_total": peso, "volume": volume, "vaos": vaos_out, "apoios": apoios_out,
            "geometria": {"bw": bw, "h": h, "cob": cob, "vaos": vaos, "larg": larg, "phi_t": phi_t_mm},
            "diagrama": {"x": xf, "Mp": Mp, "Mn": Mn, "Mp_dec": Mp_dec, "Mn_dec": Mn_dec},
            "avisos": list(dict.fromkeys(avisos)), "passos": passos}


# ====================================================================== pilares
def _peso(quadro):
    resumo = {}
    for q in quadro:
        q["total"] = q["quant"] * q["comp"]
        q["peso"] = q["total"] * bar_area(q["phi"]) * RHO_ACO
        resumo[q["phi"]] = resumo.get(q["phi"], 0.0) + q["peso"]
    return resumo, sum(resumo.values())


def _estribo_comp(a, b, cob, phi_t_mm):
    f = phi_t_mm / 1000
    return math.ceil((2 * (a - 2 * cob) + 2 * (b - 2 * cob) + 2 * max(5 * f, 0.05)) * 100) / 100


def detalhar_pilar(b: float, h: float, n_x: int, n_y: int, phi_mm: float, pe_direito: float, c: Concrete, s: Steel,
                   cob: float = 0.03, n_pav: int = 1, h_viga: float = 0.0, tracionado: bool = False) -> dict:
    """Armadura de um lance de pilar retangular b (x) × h (y): barras n_x por face paralela a x e n_y por face
    paralela a y (cantos incluídos), estribos (18.4.3), proteção contra flambagem das barras (18.2.4) e emenda por
    traspasse no pavimento seguinte (9.5.2.3, barras comprimidas; 9.5.2.2 se houver tração).

    pe_direito: piso a piso; n_pav: pavimentos do lance; h_viga: altura da viga no topo (estribos param nela).
    """
    if n_x < 2 or n_y < 2:
        raise ValueError("Pilar: ao menos 2 barras por face.")
    phi = phi_mm / 1000
    n_barras = 2 * n_x + 2 * (n_y - 2)
    # estribos: φt ≥ 5 mm e ≥ φ/4; s ≤ 20 cm, ≤ menor dimensão, ≤ 12φ (CA-50)  (18.4.3)
    phi_t = next(p for p in (5.0, 6.3, 8.0, 10.0, 12.5) if p >= max(5.0, phi_mm / 4))
    s_t = math.floor(min(0.20, min(b, h), 12 * phi) * 100) / 100
    # traspasse
    anc = ancoragem(phi_mm, c, s, True)
    if tracionado:
        l0 = traspasse(phi_mm, c, s, True, 1, 1, 100.0)
        ref = "9.5.2.2 (barras tracionadas, 100 % emendadas na mesma seção)"
    else:
        l0 = max(anc["lb"], 0.6 * anc["lb"], 15 * phi, 0.20)       # l0c ≥ lb,nec; As,calc = As,ef (a favor da segurança)
        ref = "9.5.2.3 (barras comprimidas)"
    l0 = math.ceil(l0 * 100) / 100
    comp = n_pav * pe_direito + l0
    # proteção das barras intermediárias: a até 20φt do canto (ou de barra já protegida) — 18.2.4
    lim = 20 * phi_t / 1000
    sup, grampos = 0, []                     # grampo liga as barras de faces opostas (protege 2 barras)
    for n_face, lado, outro in ((n_x, b, h), (n_y, h, b)):
        if n_face <= 2:
            continue
        esp = (lado - 2 * (cob + phi_t / 1000 + phi / 2)) / (n_face - 1)
        q = sum(1 for k in range(1, n_face - 1) if min(k, n_face - 1 - k) * esp > lim)
        if q:
            sup += 2 * q
            grampos.append((q, outro))
    n_est = n_pav * (math.ceil((pe_direito - h_viga) / s_t) + 1)
    avisos = []
    if sup:
        avisos.append(f"{sup} barra(s) intermediária(s) a mais de 20φt = {lim * 100:.0f} cm do canto: prever grampos "
                      f"suplementares φ{phi_t:g} (18.2.4).")
    if n_barras * bar_area(phi_mm) > 0.04 * b * h:
        avisos.append("Taxa de armadura acima de 4 % da seção (17.3.5.3.2): aumente a seção.")
    posicoes = [{"pos": "N1", "tipo": "longitudinal", "n": n_barras, "phi": phi_mm, "comp": comp,
                 "texto": f"{n_barras} φ{phi_mm:g} C={comp * 100:.0f} (arranque/traspasse {l0 * 100:.0f} cm)"},
                {"pos": "N2", "tipo": "estribo", "n": n_est, "phi": phi_t, "comp": _estribo_comp(b, h, cob, phi_t),
                 "texto": f"{n_est} φ{phi_t:g} c/{s_t * 100:.0f}"}]
    for q, outro in grampos:
        cg = math.ceil((outro - 2 * cob + 2 * max(5 * phi_t / 1000, 0.05)) * 100) / 100
        posicoes.append({"pos": f"N{len(posicoes) + 1}", "tipo": "grampo", "n": q * n_est, "phi": phi_t, "comp": cg,
                         "texto": f"{q} grampo(s) φ{phi_t:g} por estribo, c/{s_t * 100:.0f}"})
    quadro = [{"pos": p["pos"], "phi": p["phi"], "quant": p["n"], "comp": p["comp"]} for p in posicoes]
    resumo, peso = _peso(quadro)
    passos = [Step("Barras longitudinais", f"{n_x} por face em x, {n_y} por face em y", n_barras, f"φ{phi_mm:g}", "18.4.2"),
              Step("Estribo φt", "≥ máx(5 mm; φ/4)", phi_t, "mm", "18.4.3"),
              Step("Espaçamento dos estribos", "≤ mín(20 cm; menor dimensão; 12φ CA-50)", s_t * 100, "cm", "18.4.3"),
              Step("Traspasse", "l0 ≥ lb; ≥ 15φ; ≥ 20 cm" if not tracionado else "α0t·lb,nec", l0 * 100, "cm", ref),
              Step("Peso de aço do lance", "Σ comprimento × massa linear", peso, "kg", "")]
    return {"b": b, "h": h, "cob": cob, "n_x": n_x, "n_y": n_y, "phi": phi_mm, "phi_t": phi_t, "s_t": s_t, "l0": l0,
            "pe_direito": pe_direito, "n_pav": n_pav, "h_viga": h_viga, "posicoes": posicoes, "quadro": quadro,
            "peso_total": peso, "resumo_peso": resumo, "suplementares": sup, "avisos": avisos, "passos": passos}


# ====================================================================== sapatas
def detalhar_sapata(A: float, B: float, h: float, h0: float, As_x: float, As_y: float, ap: float, bp: float,
                    c: Concrete, s: Steel, cob: float = 0.05, pilar: dict | None = None) -> dict:
    """Armadura de sapata isolada A (x) × B (y): malha inferior de face a face com ganchos nas extremidades
    (22.6.4.1.1), espaçamento 10–20 cm; arranque do pilar (esperas) ancorado na sapata.

    As_x: área [m²] das barras paralelas a x (distribuídas na largura B); As_y idem para y.
    pilar: {"n": barras, "phi": mm, "l0": traspasse [m]} para desenhar e quantificar as esperas.
    """
    posicoes, avisos = [], []
    for nome, As, comp_dir, larg in (("x", As_x, A, B), ("y", As_y, B, A)):
        esc = None
        for phi in (8.0, 10.0, 12.5, 16.0, 20.0, 25.0):
            n = max(math.ceil(As / bar_area(phi) - 1e-9), 2)
            esp = (larg - 2 * cob) / max(n - 1, 1)
            if esp > 0.20:
                n = math.ceil((larg - 2 * cob) / 0.20) + 1
                esp = (larg - 2 * cob) / (n - 1)
            if esp >= 0.10 - 1e-9:
                esc = (phi, n, esp)
                break
        if esc is None:
            raise ValueError(f"Armadura {nome} da sapata não cabe com espaçamento ≥ 10 cm: aumente a altura.")
        phi, n, esp = esc
        gk = gancho(phi)
        ponta = max(gk["ponta"], min(h0 - 2 * cob, 0.30))
        reto = comp_dir - 2 * cob
        comp = math.ceil((reto + 2 * ponta) * 100) / 100
        posicoes.append({"pos": f"N{len(posicoes) + 1}", "tipo": f"malha {nome}", "dir": nome, "n": n, "phi": phi,
                         "esp": esp, "reto": reto, "ponta": ponta, "comp": comp,
                         "texto": f"{n} φ{phi:g} c/{math.floor(esp * 100):.0f} C={comp * 100:.0f}"})
    if pilar:
        phi_p = pilar["phi"]
        anc = ancoragem(phi_p, c, s, True)
        dentro = h - cob - posicoes[0]["phi"] / 1000 - posicoes[1]["phi"] / 1000
        pe = max(0.20, 0.15 + 8 * phi_p / 1000)                     # pé horizontal sobre a malha
        if dentro < 0.6 * anc["lb"]:
            avisos.append(f"Altura útil para ancorar as esperas φ{phi_p:g} ({dentro * 100:.0f} cm) menor que "
                          f"0,6·lb = {0.6 * anc['lb'] * 100:.0f} cm: aumente h ou use bitola menor (CONFERIR).")
        comp = math.ceil((dentro + pilar["l0"] + pe) * 100) / 100
        posicoes.append({"pos": f"N{len(posicoes) + 1}", "tipo": "espera", "n": pilar["n"], "phi": phi_p, "comp": comp,
                         "dentro": dentro, "pe": pe, "acima": pilar["l0"],
                         "texto": f"{pilar['n']} φ{phi_p:g} C={comp * 100:.0f} (esperas do pilar)"})
        nt = 3
        phi_t = pilar.get("phi_t", 5.0)
        posicoes.append({"pos": f"N{len(posicoes) + 1}", "tipo": "estribo de arranque", "n": nt, "phi": phi_t,
                         "comp": _estribo_comp(ap, bp, 0.03, phi_t), "texto": f"{nt} φ{phi_t:g} dentro da sapata"})
    quadro = [{"pos": p["pos"], "phi": p["phi"], "quant": p["n"], "comp": p["comp"]} for p in posicoes]
    resumo, peso = _peso(quadro)
    vol = A * B * h0 + (h - h0) / 3 * (A * B + ap * bp + math.sqrt(A * B * ap * bp)) if h > h0 else A * B * h
    passos = [Step(f"Malha {p['dir']}", p["texto"], p["n"] * bar_area(p["phi"]) * 1e4, "cm² efetiva", "22.6.4.1.1")
              for p in posicoes if "dir" in p]
    passos += [Step("Peso de aço", "Σ comprimento × massa linear", peso, "kg", ""),
               Step("Volume de concreto (tronco de pirâmide)", "A·B·h0 + troncos", vol, "m³", "")]
    return {"A": A, "B": B, "h": h, "h0": h0, "ap": ap, "bp": bp, "cob": cob, "posicoes": posicoes, "quadro": quadro,
            "peso_total": peso, "resumo_peso": resumo, "volume": vol, "avisos": avisos, "passos": passos}
