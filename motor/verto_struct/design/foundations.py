"""Fundações — sapatas isoladas rígidas, blocos sobre estacas (bielas) e capacidade de carga de estacas (SPT).

Normas: ABNT NBR 6122:2019 (errata 2021, Emenda 2022 — "NBR 6122:2022") e NBR 6118:2023 (22.6 sapatas,
22.7 blocos). Métodos clássicos da literatura brasileira, com a fonte indicada em cada um:
  - sapata: tensões no solo sem tração (integração numérica), rigidez (22.6.1), flexão pelo método do CEB-70
    (seção S1 a 0,15·ap da face), compressão diagonal no contorno do pilar (22.6.2 / 19.5.3.1);
  - blocos: método das bielas (Blévot & Frémy, 1967) para 2, 3 e 4 estacas;
  - estacas: Aoki-Velloso (1975) e Décourt-Quaresma (1978/1996), coeficientes de Cintra & Aoki (2010).
Itens marcados CONFERIR (fatores de segurança da NBR 6122:2022, limites de tensão nas bielas, acréscimo de
tensão na borda da sapata) seguem a prática consolidada e devem ser confirmados no texto oficial.
Unidades: kN, m, kPa (tensões no solo), MPa onde indicado.
"""
from __future__ import annotations

import math

import numpy as np

from .beam import flexao_retangular
from .materials import Concrete, Step, Steel, bar_area

GAMMA_F = 1.4


# ====================================================================== sapata isolada
def tensoes_solo(N: float, Mx: float, My: float, A: float, B: float, n: int = 80) -> dict:
    """Pressões de contato sob sapata rígida A (x) × B (y), sem tração, por equilíbrio numérico.

    N > 0 compressão (kN); Mx gira em torno de x (excentricidade ey = Mx/N, em y); My → ex = My/N.
    Retorna σmáx, σmín, fração comprimida e a grade de pressões (kPa).
    """
    ex, ey = My / N, Mx / N
    if abs(ex) / A + abs(ey) / B >= 0.5:
        return {"ok": False, "motivo": "Resultante fora da base (tombamento)."}
    xs = (np.arange(n) + 0.5) / n * A - A / 2
    ys = (np.arange(n) + 0.5) / n * B - B / 2
    X, Y = np.meshgrid(xs, ys)
    dA = A * B / n**2
    # distribuição linear (núcleo central) — exata se não houver tração
    p = np.array([N / (A * B), 12 * My / (A**3 * B), 12 * Mx / (A * B**3)])
    no_nucleo = 6 * abs(ex) / A + 6 * abs(ey) / B <= 1.0
    for _ in range(0 if no_nucleo else 200):
        s = p[0] + p[1] * X + p[2] * Y
        c = s > 0
        sc = np.where(c, s, 0.0)
        R = np.array([sc.sum() * dA - N, (sc * X).sum() * dA - My, (sc * Y).sum() * dA - Mx])
        if np.abs(R).max() < 1e-9 * max(N, 1.0):
            break
        Xc, Yc = X[c], Y[c]
        J = dA * np.array([[c.sum(), Xc.sum(), Yc.sum()],
                           [Xc.sum(), (Xc * Xc).sum(), (Xc * Yc).sum()],
                           [Yc.sum(), (Xc * Yc).sum(), (Yc * Yc).sum()]])
        p = p - np.linalg.solve(J, R)
    s = np.maximum(p[0] + p[1] * X + p[2] * Y, 0.0)
    # valores exatos nos cantos do plano (a grade mede no centro das células)
    corners = [p[0] + p[1] * cx + p[2] * cy for cx in (-A / 2, A / 2) for cy in (-B / 2, B / 2)]
    return {"ok": True, "sigma_max": float(max(corners)), "sigma_min": float(max(min(corners), 0.0)),
            "frac_comprimida": float((s > 0).mean()), "plano": p, "grade": s, "X": X, "Y": Y, "dA": dA,
            "ex": ex, "ey": ey}


def sapata_isolada(Nk: float, ap: float, bp: float, sigma_adm: float, c: Concrete, s: Steel,
                   Mxk: float = 0.0, Myk: float = 0.0, pp: float = 0.05, cobrimento: float = 0.05,
                   fator_borda: float = 1.3, passo: float = 0.05, h_min: float = 0.40) -> dict:
    """Dimensiona sapata isolada rígida sob pilar ap (x) × bp (y).

    Nk, Mxk, Myk: esforços CARACTERÍSTICOS (serviço) no topo da sapata; σadm do solo (kPa) do estudo geotécnico.
    pp: acréscimo para peso próprio + solo sobre a sapata (fração de Nk).
    Critérios (CONFERIR com NBR 6122:2022): σmédio ≤ σadm; σmáx ≤ fator_borda·σadm; área comprimida ≥ 2/3.
    Abas iguais nas duas direções (A − ap = B − bp); dimensões múltiplas de 'passo'.
    """
    passos = []
    Nt = Nk * (1 + pp)
    A0 = Nt / sigma_adm
    # abas iguais: (ap + 2c)(bp + 2c) = A0
    cc = (-(ap + bp) + math.sqrt((ap + bp) ** 2 - 4 * (ap * bp - A0))) / 4
    rnd = lambda v: math.ceil(v / passo - 1e-9) * passo
    A, B = rnd(ap + 2 * cc), rnd(bp + 2 * cc)
    for _ in range(200):
        t = tensoes_solo(Nt, Mxk, Myk, A, B)
        if t["ok"] and Nt / (A * B) <= sigma_adm * (1 + 1e-9) and t["sigma_max"] <= fator_borda * sigma_adm \
                and t["frac_comprimida"] >= 2 / 3 - 1e-9:
            break
        A, B = A + passo, B + passo
    else:
        return {"ok": False, "motivo": "Não foi possível atender às tensões no solo."}
    passos += [Step("Carga total no solo", "Nk·(1 + pp)", Nt, "kN", "NBR 6122"),
               Step("Área necessária", "Nt/σadm", A0, "m²", "NBR 6122"),
               Step("Dimensões A × B", "abas iguais; múltiplos de 5 cm", A, f"× {B:.2f} m", ""),
               Step("σmáx / σmín", "contato sem tração (integração)", t["sigma_max"], f"/ {t['sigma_min']:.1f} kPa",
                    f"σmáx ≤ {fator_borda:g}·σadm = {fator_borda * sigma_adm:.0f} kPa — CONFERIR"),
               Step("Área comprimida", "≥ 2/3", t["frac_comprimida"] * 100, "%", "NBR 6122 — CONFERIR")]
    # altura: sapata rígida (NBR 6118 22.6.1): h ≥ (A − ap)/3
    h = max(rnd((A - ap) / 3), rnd((B - bp) / 3), h_min)
    h0 = max(rnd(h / 3), 0.20)
    phi_est = 0.010
    d = h - cobrimento - phi_est
    passos += [Step("h (sapata rígida)", "h ≥ (A − ap)/3", h, "m", "NBR 6118 22.6.1"),
               Step("h0 (rodapé)", "≥ h/3 e ≥ 20 cm", h0, "m", "prática"),
               Step("d", "h − c − φ", d, "m", "")]
    # flexão — CEB-70: seção S1 a 0,15·ap para dentro da face do pilar; pressões de cálculo γf·σ (sem peso próprio)
    tc = tensoes_solo(Nk, Mxk, Myk, A, B)
    g = tc["grade"] * GAMMA_F
    X, Y, dA = tc["X"], tc["Y"], tc["dA"]
    arm = {}
    for nome, coord, a_p, larg, outro in (("x", X, ap, B, bp), ("y", Y, bp, A, ap)):
        x1 = a_p / 2 - 0.15 * a_p
        M = max(float((g * np.maximum(coord - x1, 0)).sum() * dA), float((g * np.maximum(-coord - x1, 0)).sum() * dA))
        d_ef = min(d, 1.5 * ((A if nome == "x" else B) - a_p) / 2)      # CEB: d ≤ 1,5·c1
        f = flexao_retangular(M, larg, h, d_ef, c, s)
        As = max(f["As"], 0.0010 * larg * h)                            # mínimo prático 0,10 % (CONFERIR)
        sp = None
        for phi in (10.0, 12.5, 16.0, 20.0):
            nbar = math.ceil(As / bar_area(phi))
            esp = (larg - 2 * cobrimento) / max(nbar - 1, 1)
            if 0.10 <= esp <= 0.20 or (phi == 20.0):
                sp = (phi, max(nbar, 2), min(esp, 0.20))
                break
        arm[nome] = {"M1d": M, "As_cm2": As * 1e4, "sugestao": f"{sp[1]} φ{sp[0]:g} c/{sp[2]*100:.0f}" if sp else "rever"}
        passos += [Step(f"M1d (S1, direção {nome})", "∫ γf·σ·(x − x1) dA, x1 = ap/2 − 0,15·ap", M, "kN·m", "CEB-70 / NBR 6118 22.6.4"),
                   Step(f"As direção {nome}", "flexão com bw = largura da sapata; d ≤ 1,5·c1", As * 1e4, "cm²",
                        "NBR 6118 17.3 / mín. 0,10 % CONFERIR")]
    # compressão diagonal no contorno do pilar
    av = 1 - c.fck / 250
    u0 = 2 * (ap + bp)
    Fsd = GAMMA_F * Nk
    tau = Fsd / (u0 * d)
    trd2 = 0.27 * av * c.fcd
    passos += [Step("τSd no contorno do pilar", "γf·Nk/(u0·d)", tau / 1e3, "MPa", "NBR 6118 22.6.2 / 19.5.3.1"),
               Step("τRd2", "0,27·αv·fcd", trd2 / 1e3, "MPa", "19.5.3.1")]
    ok = tau <= trd2
    return {"ok": ok, "A": A, "B": B, "h": h, "h0": h0, "d": d, "sigma_max": t["sigma_max"],
            "sigma_min": t["sigma_min"], "sigma_med": Nt / (A * B), "frac_comprimida": t["frac_comprimida"],
            "armadura": arm, "tau_util": tau / trd2, "grade": t["grade"], "passos": passos}


# ====================================================================== bloco sobre estacas (Blévot)
_BLEVOT = {2: 1.4, 3: 1.75, 4: 2.1}      # limite da biela junto ao pilar: coef·Kr·fcd (Blévot) — CONFERIR com 22.7


def posicoes_estacas(n: int, e: float) -> np.ndarray:
    if n == 1:
        return np.zeros((1, 2))
    if n == 2:
        return np.array([[-e / 2, 0.0], [e / 2, 0.0]])
    if n == 3:
        r = e / math.sqrt(3)
        return np.array([[r * math.cos(a), r * math.sin(a)] for a in (math.pi / 2, math.pi * 7 / 6, math.pi * 11 / 6)])
    if n == 4:
        return np.array([[-e / 2, -e / 2], [e / 2, -e / 2], [e / 2, e / 2], [-e / 2, e / 2]])
    raise ValueError("Blévot implementado para 1 a 4 estacas.")


def cargas_estacas(N: float, Mx: float, My: float, pos: np.ndarray) -> np.ndarray:
    """Distribuição em bloco rígido: Ni = N/n + My·xi/Σx² + Mx·yi/Σy²."""
    x, y = pos[:, 0], pos[:, 1]
    sx, sy = (x**2).sum(), (y**2).sum()
    return N / len(pos) + (My * x / sx if sx else 0.0) + (Mx * y / sy if sy else 0.0)


def bloco_estacas(Nd: float, n: int, ap: float, phi_e: float, c: Concrete, s: Steel, e: float | None = None,
                  Mxd: float = 0.0, Myd: float = 0.0, Q_adm: float | None = None, Kr: float = 0.95,
                  theta_alvo: float = 50.0, cobrimento: float = 0.05) -> dict:
    """Bloco rígido sobre 2, 3 ou 4 estacas pelo método das bielas (Blévot).

    Nd: normal de CÁLCULO (kN); ap: lado do pilar (quadrado equivalente); phi_e: diâmetro da estaca;
    e: distância entre eixos (padrão 3·φe); Q_adm: carga admissível da estaca (serviço) p/ verificação com Nd/γf.
    Ângulo das bielas entre 45° e 55° (Blévot); d escolhido para θ = theta_alvo.
    """
    if n not in (2, 3, 4):
        raise ValueError("Use 2, 3 ou 4 estacas (1 estaca: bloco de transição, fora do escopo).")
    e = 3 * phi_e if e is None else e
    pos = posicoes_estacas(n, e)
    # distância horizontal da biela (Blévot): do ponto a 0,25ap (2), 0,3ap (3), 0,35·√2·ap/... (4) ao eixo da estaca
    lev = {2: e / 2 - ap / 4, 3: e / math.sqrt(3) - 0.3 * ap, 4: e * math.sqrt(2) / 2 - ap * math.sqrt(2) / 4}[n]
    th = math.radians(theta_alvo)
    d = lev * math.tan(th)
    d = math.ceil(d / 0.05) * 0.05
    th = math.atan(d / lev)
    thg = math.degrees(th)
    # tirantes
    H = Nd / n * lev / d                                # componente horizontal radial de cada biela
    T = {2: H, 3: H / math.sqrt(3), 4: H / math.sqrt(2)}[n]
    As = T / s.fyd
    # tensões nas bielas
    Ap, Ae = ap * ap, math.pi * phi_e**2 / 4
    sin2 = math.sin(th) ** 2
    s_pil = Nd / (Ap * sin2)
    s_est = Nd / (n * Ae * sin2)
    lim_pil = _BLEVOT[n] * Kr * c.fcd
    lim_est = 0.85 * Kr * c.fcd
    Ni = cargas_estacas(Nd, Mxd, Myd, pos)
    h = d + max(0.10, phi_e / 5) + 0.05
    passos = [Step("Espaçamento entre estacas", "e (padrão 3φe)", e, "m", "prática"),
              Step("Braço horizontal da biela", "Blévot", lev, "m", "Blévot & Frémy (1967)"),
              Step("d", f"braço·tan θ (θ alvo {theta_alvo:g}°)", d, "m", ""),
              Step("θ da biela", "atan(d/braço) — 45° a 55°", thg, "°", "Blévot"),
              Step("Força no tirante (por lado)", {2: "Nd(2e − ap)/(8d)", 3: "Nd(e·√3/3 − 0,3ap)/(3d·√3)",
                                                    4: "Nd(2e − ap)/(16d)"}[n], T, "kN", "Blévot"),
              Step("As do tirante (por lado)", "T/fyd", As * 1e4, "cm²", "NBR 6118 22.7.4"),
              Step("σ biela junto ao pilar", "Nd/(Ap·sen²θ)", s_pil / 1e3, f"MPa (lim {lim_pil/1e3:.1f})",
                   f"{_BLEVOT[n]}·Kr·fcd — CONFERIR"),
              Step("σ biela junto à estaca", "Nd/(n·Ae·sen²θ)", s_est / 1e3, f"MPa (lim {lim_est/1e3:.1f})",
                   "0,85·Kr·fcd — CONFERIR"),
              Step("Carga máx. na estaca (cálculo)", "N/n + ΣM·xi/Σx²", float(Ni.max()), "kN", "bloco rígido")]
    ok = 45 - 1e-6 <= thg <= 55 + 1e-6 and s_pil <= lim_pil and s_est <= lim_est and Ni.min() >= 0
    if Q_adm is not None:
        passos.append(Step("Carga máx. na estaca (serviço)", "Ni,máx/γf", float(Ni.max()) / GAMMA_F, f"kN (Qadm {Q_adm:.0f})", ""))
        ok = ok and Ni.max() / GAMMA_F <= Q_adm
    return {"ok": bool(ok), "n": n, "e": e, "d": d, "h": h, "theta": thg, "T": T, "As_cm2": As * 1e4,
            "sigma_pilar": s_pil / 1e3, "sigma_estaca": s_est / 1e3, "lim_pilar": lim_pil / 1e3, "lim_estaca": lim_est / 1e3,
            "N_estacas": Ni, "posicoes": pos, "tracao_em_estaca": bool(Ni.min() < 0), "passos": passos}


# ====================================================================== capacidade de carga de estacas (SPT)
# Aoki-Velloso — K (kPa) e α (%) (Aoki & Velloso, 1975; Cintra & Aoki, 2010)
AOKI_SOLO = {
    "areia": (1000, 1.4), "areia siltosa": (800, 2.0), "areia silto-argilosa": (700, 2.4),
    "areia argilosa": (600, 3.0), "areia argilo-siltosa": (500, 2.8),
    "silte": (400, 3.0), "silte arenoso": (550, 2.2), "silte areno-argiloso": (450, 2.8),
    "silte argiloso": (230, 3.4), "silte argilo-arenoso": (250, 3.0),
    "argila": (200, 6.0), "argila arenosa": (350, 2.4), "argila areno-siltosa": (300, 2.8),
    "argila siltosa": (220, 4.0), "argila silto-arenosa": (330, 3.0),
}
# F1, F2 (Cintra & Aoki, 2010); pré-moldada: F1 = 1 + D/0,80, F2 = 2·F1
AOKI_ESTACA = {"franki": (2.50, 5.00), "metalica": (1.75, 3.50), "escavada": (3.00, 6.00),
               "helice": (2.00, 4.00), "raiz": (2.00, 4.00), "omega": (2.00, 4.00), "pre-moldada": (None, None)}
# Décourt-Quaresma — C (kPa) e α, β (Décourt, 1996) por grupo de solo
DQ_C = {"argila": 120, "silte argiloso": 200, "silte arenoso": 250, "areia": 400}
DQ_AB = {   # (α_argila, α_intermediário, α_areia), (β_argila, β_intermediário, β_areia) — CONFERIR
    "cravada": ((1.0, 1.0, 1.0), (1.0, 1.0, 1.0)), "pre-moldada": ((1.0, 1.0, 1.0), (1.0, 1.0, 1.0)),
    "metalica": ((1.0, 1.0, 1.0), (1.0, 1.0, 1.0)), "franki": ((1.0, 1.0, 1.0), (1.0, 1.0, 1.0)),
    "escavada": ((0.85, 0.60, 0.50), (0.80, 0.65, 0.50)), "helice": ((0.30, 0.30, 0.30), (1.0, 1.0, 1.0)),
    "raiz": ((0.85, 0.60, 0.50), (1.5, 1.5, 1.5)), "omega": ((1.0, 1.0, 1.0), (1.0, 1.0, 1.0)),
}


def _grupo(solo: str) -> str:
    solo = solo.lower()
    if solo.startswith("areia"):
        return "areia"
    if solo.startswith("argila"):
        return "argila"
    return "silte arenoso" if "aren" in solo else "silte argiloso"


def capacidade_estaca(spt: list, solos: list, D: float, L: float, tipo: str = "helice", FS: float = 2.0,
                      metodo: str = "ambos") -> dict:
    """Capacidade de carga por Aoki-Velloso e Décourt-Quaresma a partir de sondagem SPT.

    spt[i], solos[i]: N_SPT e tipo de solo do metro i (i = 0 → 0–1 m). D: diâmetro (m); L: comprimento (m).
    Carga admissível: Qult/FS (FS = 2 para métodos semiempíricos — CONFERIR NBR 6122:2022 8.2.1).
    Décourt: também Pp/4 + Pl/1,3 (Décourt-Quaresma original); adota-se o menor.
    """
    nL = int(round(L))
    if nL < 2 or nL + 1 > len(spt):
        raise ValueError("A sondagem precisa ir pelo menos 1 m abaixo da ponta da estaca.")
    Ap, U = math.pi * D**2 / 4, math.pi * D
    out, passos = {}, []
    if metodo in ("ambos", "aoki"):
        if tipo == "pre-moldada":
            F1 = 1 + D / 0.80
            F2 = 2 * F1
        else:
            F1, F2 = AOKI_ESTACA[tipo]
        Kp, _ = AOKI_SOLO[solos[nL - 1]]
        Np = min(spt[nL - 1], 50)
        Rp = Kp * Np / F1 * Ap
        Rl = sum(AOKI_SOLO[solos[i]][1] / 100 * AOKI_SOLO[solos[i]][0] * min(spt[i], 50) / F2 * U * 1.0 for i in range(nL))
        Qult = Rp + Rl
        out["aoki"] = {"Rp": Rp, "Rl": Rl, "Qult": Qult, "Qadm": Qult / FS}
        passos += [Step("Aoki-Velloso: F1, F2", "Cintra & Aoki (2010)", F1, f"/ {F2:.2f}", ""),
                   Step("Aoki-Velloso: Rp", "K·Np/F1·Ap", Rp, "kN", "Aoki & Velloso (1975)"),
                   Step("Aoki-Velloso: Rl", "Σ α·K·N/F2·U·Δl", Rl, "kN", ""),
                   Step("Aoki-Velloso: Qadm", "(Rp + Rl)/FS", Qult / FS, "kN", f"FS = {FS:g} — CONFERIR")]
    if metodo in ("ambos", "decourt"):
        g = _grupo(solos[nL - 1])
        C = DQ_C[g]
        Nps = [spt[k] for k in (nL - 2, nL - 1, nL) if 0 <= k < len(spt)]
        Np = sum(min(v, 50) for v in Nps) / len(Nps)
        Nl = [min(max(spt[i], 3), 50) for i in range(nL - 1)]           # fuste, sem o metro da ponta
        Nlm = sum(Nl) / len(Nl)
        ia = {"argila": 0, "silte argiloso": 1, "silte arenoso": 1, "areia": 2}[g]
        al, be = DQ_AB.get(tipo, DQ_AB["cravada"])
        Rp = al[ia] * C * Np * Ap
        Rl = be[ia] * 10 * (Nlm / 3 + 1) * U * (nL - 1)
        Qult = Rp + Rl
        Qadm = min(Qult / FS, Rp / 4 + Rl / 1.3)
        out["decourt"] = {"Rp": Rp, "Rl": Rl, "Qult": Qult, "Qadm": Qadm}
        passos += [Step("Décourt-Quaresma: C, α, β", "Décourt (1996)", C, f"kPa; α {al[ia]}, β {be[ia]}", "CONFERIR"),
                   Step("Décourt-Quaresma: Rp", "α·C·Np·Ap (Np: média ponta ± 1 m)", Rp, "kN", "Décourt & Quaresma (1978)"),
                   Step("Décourt-Quaresma: Rl", "β·10·(N̄l/3 + 1)·U·L", Rl, "kN", ""),
                   Step("Décourt-Quaresma: Qadm", "mín[Qult/FS; Rp/4 + Rl/1,3]", Qadm, "kN", "CONFERIR")]
    Qadm = min(v["Qadm"] for v in out.values())
    passos.append(Step("Carga admissível adotada", "menor entre os métodos", Qadm, "kN", "critério conservador"))
    return {"metodos": out, "Qadm": Qadm, "passos": passos, "ok": True}
