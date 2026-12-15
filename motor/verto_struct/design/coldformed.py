"""Perfis formados a frio (U e U enrijecido), terças e tesouras — ABNT NBR 14762:2010 (confirmada em 2023).

Método das larguras efetivas. Propriedades pela linha média (cantos vivos); larguras planas descontam o raio
interno ri = t. Eixo x = eixo de simetria (maior inércia); eixo y paralelo à alma.

Flambagem distorcional (9.7.3 e 9.8.2.3): Ndist e Mdist por análise elástica de faixas finitas (módulo fsm),
sem a restrição rotacional das telhas (a favor da segurança).
NÃO VERIFICADO: ligações, seção líquida e enrugamento da alma (web crippling).
Unidades: dimensões do perfil em mm na entrada; resultados em kN, m, kN·m.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from ..model import Material, Model, Section
from ..solver import solve
from . import fsm
from .materials import Step

E = 200e6          # kN/m²
G = 77e6
GAMMA_C = 1.20     # compressão
GAMMA_M = 1.10     # flexão, cortante e escoamento da seção bruta
ACOS = {"ZAR230": 230.0, "ZAR345": 345.0, "CF26": 260.0, "A36": 250.0}
AVISO_DIST = ("Flambagem distorcional (NBR 14762, 9.7.3 e 9.8.2.3) com Ndist/Mdist por faixas finitas, sem a restrição "
              "rotacional das telhas/ligações (a favor da segurança). Perfil U sem enrijecedor: não se aplica.")


@lru_cache(maxsize=64)
def _dist_base(bw, bf, D, t, carga):
    r = fsm.distorcional_ue(bw, bf, D, t, E, 0.3, carga)
    return r["critico"], r["Ld"], r["distinto"]


def distorcional(p: "PerfilFrio", carga: str, Lm: float | None = None) -> dict:
    """Ndist (kN) ou Mdist (kN·m) elástico do perfil Ue — mínimo distorcional da curva de assinatura.

    Travamentos com Lm menor que a meia-onda distorcional aumentariam o valor crítico, mas o menor autovalor da
    faixa finita nesse comprimento pode ser de outro modo (local); o aumento é desprezado (a favor da segurança).
    """
    crit, Ld, distinto = _dist_base(p.bw, p.bf, p.D, p.t, carga)
    return {"critico": crit, "Ld": Ld, "distinto": distinto, "travado": bool(Lm and Lm < Ld)}


def chi_dist(l: float) -> float:
    """χdist (9.7.3 / 9.8.2.3): 1 para λdist ≤ 0,561; senão (1 − 0,25/λ^1,2)/λ^1,2."""
    return 1.0 if l <= 0.561 else (1 - 0.25 / l**1.2) / l**1.2


class PerfilFrio:
    """U (D = 0) ou U enrijecido: alma bw × aba bf × enrijecedor D × espessura t (mm, medidas externas)."""

    def __init__(self, bw: float, bf: float, D: float, t: float):
        if min(bw, bf, t) <= 0 or D < 0 or bw <= 6 * t or bf <= 4 * t or (D and D <= 3 * t):
            raise ValueError("Dimensões de perfil formado a frio inválidas.")
        self.bw, self.bf, self.D, self.t = (v / 1000 for v in (bw, bf, D, t))
        self.nome = (f"Ue {bw:g}×{bf:g}×{D:g}×{t:g}" if D else f"U {bw:g}×{bf:g}×{t:g}")
        t_ = self.t
        h = self.bw - t_
        b = self.bf - (t_ if D else t_ / 2)
        dl = self.D - t_ / 2 if D else 0.0
        pts = ([(b, -h / 2 + dl)] if D else []) + [(b, -h / 2), (0.0, -h / 2), (0.0, h / 2), (b, h / 2)]
        if D:
            pts.append((b, h / 2 - dl))
        self._propriedades(np.array(pts))
        ri = t_
        self.w_alma = self.bw - 2 * (ri + t_)
        self.w_aba = self.bf - (2 if D else 1) * (ri + t_)
        self.w_enr = self.D - (ri + t_) if D else 0.0

    def _propriedades(self, p):
        t = self.t
        seg = [(p[i], p[i + 1]) for i in range(len(p) - 1)]
        L = np.array([np.linalg.norm(b - a) for a, b in seg])
        A = t * L.sum()
        mid = np.array([(a + b) / 2 for a, b in seg])
        cg = (mid * L[:, None]).sum(axis=0) / L.sum()
        q = p - cg
        seg = [(q[i], q[i + 1]) for i in range(len(q) - 1)]

        def integ(f, g):        # ∫ f·g dA para funções lineares em cada trecho
            return sum(t * Ls / 6 * (2 * f[i] * g[i] + 2 * f[i + 1] * g[i + 1] + f[i] * g[i + 1] + f[i + 1] * g[i])
                       for i, Ls in enumerate(L))
        x, y = q[:, 0], q[:, 1]
        Ix, Iy = integ(y, y), integ(x, x)
        w = np.zeros(len(q))
        for i, (a, b) in enumerate(seg):
            w[i + 1] = w[i] + a[0] * b[1] - b[0] * a[1]
        um = np.ones(len(q))
        w -= integ(w, um) / A
        x0 = integ(w, y) / Ix           # centro de torção em relação ao CG (sobre o eixo de simetria)
        wc = w - x0 * y
        wc -= integ(wc, um) / A
        self.A, self.Ix, self.Iy = A, Ix, Iy
        self.Wx = Ix / (self.bw / 2)
        self.Wy = Iy / max(x.max() + t / 2, -(x.min() - t / 2))
        self.xg = cg[0]
        self.x0 = x0
        self.J = L.sum() * t**3 / 3
        self.Cw = integ(wc, wc)
        self.rx, self.ry = math.sqrt(Ix / A), math.sqrt(Iy / A)
        self.r0 = math.sqrt(self.rx**2 + self.ry**2 + x0**2)

    @property
    def massa(self):
        return self.A * 7850


def largura_efetiva(b: float, t: float, k: float, sigma: float) -> float:
    """bef = b·(1 − 0,22/λp)/λp ≤ b, λp = (b/t)/(0,95·√(k·E/σ)) (9.2.2)."""
    if sigma <= 0 or b <= 0:
        return b
    lp = (b / t) / (0.95 * math.sqrt(k * E / sigma))
    return b if lp <= 0.673 else b * (1 - 0.22 / lp) / lp


def _aba_enrijecida(p: PerfilFrio, sigma: float):
    """Elemento com enrijecedor de borda (9.2.3): devolve (be1, be2, ds) — junto à alma, junto à ponta, enrijecedor."""
    t, b, d = p.t, p.w_aba, p.w_enr
    def_ = largura_efetiva(d, t, 0.43, sigma)
    lp0 = (b / t) / (0.623 * math.sqrt(E / sigma))
    if lp0 <= 0.673:
        return b / 2, b / 2, def_
    Ia = min(399 * t**4 * abs(0.487 * lp0 - 0.328) ** 3, t**4 * (56 * lp0 + 5))
    Is = t * d**3 / 12
    r = min(Is / Ia, 1.0)
    n = max(0.582 - 0.122 * lp0, 1 / 3)
    Db = p.D / b
    k = (4.82 - 5 * Db) * r**n + 0.43 if Db > 0.25 else 3.57 * r**n + 0.43
    if Db > 0.8:
        raise ValueError("Enrijecedor longo demais (D/b > 0,8).")
    bef = largura_efetiva(b, t, min(k, 4.0), sigma)
    be2 = bef / 2 * r
    return bef - be2, be2, def_ * r


def area_efetiva(p: PerfilFrio, sigma: float) -> float:
    """Aef em compressão uniforme à tensão σ."""
    t = p.t
    perda = p.w_alma - largura_efetiva(p.w_alma, t, 4.0, sigma)
    if p.D:
        be1, be2, ds = _aba_enrijecida(p, sigma)
        perda += 2 * ((p.w_aba - be1 - be2) + (p.w_enr - ds))
    else:
        perda += 2 * (p.w_aba - largura_efetiva(p.w_aba, t, 0.43, sigma))
    return p.A - perda * t


def secao_efetiva_x(p: PerfilFrio, fy: float):
    """W e I efetivos para flexão em torno de x (aba superior comprimida), iterando a linha neutra."""
    t, h = p.t, p.bw
    yn = 0.0                                     # posição da LN (a partir do meio da altura, + para cima)
    for _ in range(60):
        yc, yt = h / 2 - yn, h / 2 + yn
        smax = fy if yc >= yt else fy * yc / yt   # escoa primeiro a fibra mais afastada
        furos = []                                # (área, y do centro, inércia própria)
        if p.D:
            be1, be2, ds = _aba_enrijecida(p, smax)
            falta = p.w_aba - be1 - be2
            dl = p.w_enr - ds
            if dl > 0:
                y = h / 2 - (p.D - p.w_enr) - ds - dl / 2
                furos.append((dl * t, y, t * dl**3 / 12))
        else:
            falta = p.w_aba - largura_efetiva(p.w_aba, t, 0.43, smax)
        if falta > 0:
            furos.append((falta * t, h / 2 - t / 2, 0.0))
        # alma com gradiente
        w = p.w_alma
        topo = w / 2 - yn
        s1 = smax * max(topo, 1e-9) / yc
        psi = -(w / 2 + yn) / max(topo, 1e-9)
        k = 4 + 2 * (1 - psi) ** 3 + 2 * (1 - psi)
        bef = largura_efetiva(w, t, k, s1)
        b1 = bef / (3 - psi)
        b2 = bef / 2 if psi <= -0.236 else bef - b1
        falta_w = topo - (b1 + b2)
        if bef < w and falta_w > 1e-9:
            y = w / 2 - b1 - falta_w / 2
            furos.append((falta_w * t, y, t * falta_w**3 / 12))
        A = p.A - sum(f[0] for f in furos)
        novo = -sum(f[0] * f[1] for f in furos) / A
        if abs(novo - yn) < 1e-7:
            break
        yn = 0.5 * (yn + novo)
    I = p.Ix - sum(a * y**2 + i for a, y, i in furos) - A * yn**2
    return I / max(h / 2 - yn, h / 2 + yn), I


def chi(l0: float) -> float:
    """Fator de redução da flambagem global à compressão (9.7.2)."""
    return 0.658 ** (l0**2) if l0 <= 1.5 else 0.877 / l0**2


def compressao(p: PerfilFrio, fy_MPa: float, Lx: float, Ly: float, Lt: float) -> dict:
    fy = fy_MPa * 1e3
    Nex = math.pi**2 * E * p.Ix / Lx**2
    Ney = math.pi**2 * E * p.Iy / Ly**2
    Nez = (math.pi**2 * E * p.Cw / Lt**2 + G * p.J) / p.r0**2
    beta = 1 - (p.x0 / p.r0) ** 2
    Nexz = (Nex + Nez) / (2 * beta) * (1 - math.sqrt(max(1 - 4 * Nex * Nez * beta / (Nex + Nez) ** 2, 0)))
    Ne = min(Ney, Nexz)
    l0 = math.sqrt(p.A * fy / Ne)
    X = chi(l0)
    Aef = area_efetiva(p, X * fy)
    Nrd_g = X * Aef * fy / GAMMA_C
    Nrd = Nrd_g
    esb = max(Lx / p.rx, Ly / p.ry)
    extra = []
    if p.D:
        dd = distorcional(p, "compressao", Lt)
        ld = math.sqrt(p.A * fy / dd["critico"])
        Nrd_d = chi_dist(ld) * p.A * fy / GAMMA_C
        Nrd = min(Nrd_g, Nrd_d)
        extra = [Step("Ndist (faixas finitas)", f"meia-onda {dd['Ld'] * 100:.0f} cm" + ("" if dd["distinto"] else " (sem mínimo distinto: meia-onda analítica)"),
                      dd["critico"], "kN", "9.7.3"),
                 Step("λdist / χdist", "√(A·fy/Ndist)", ld, f"/ {chi_dist(ld):.3f}", "9.7.3"),
                 Step("Nc,Rd,dist", "χdist·A·fy/1,20", Nrd_d, "kN", "9.7.3")]
    passos = [Step("Ney / Nexz / Ne", "flexão em y; flexo-torção", Ney, f"/ {Nexz:.1f} / {Ne:.1f} kN", "9.7.2"),
              Step("λ0 / χ", "√(A·fy/Ne)", l0, f"/ {X:.3f}", "9.7.2"),
              Step("Aef (σ = χ·fy)", "larguras efetivas", Aef * 1e4, "cm²", "9.2"),
              Step("Nc,Rd (global + local)", "χ·Aef·fy/1,20", Nrd_g, "kN", "9.7.2")] + extra + [
              Step("Nc,Rd", "menor valor", Nrd, "kN", "9.7"),
              Step("Esbeltez KL/r", "≤ 200", esb, "", "9.7.4")]
    return {"Nrd": Nrd, "esbeltez": esb, "ok_esb": esb <= 200, "passos": passos}


def flexao_x(p: PerfilFrio, fy_MPa: float, Lb: float, Cb: float = 1.0) -> dict:
    """MRd em torno de x: início de escoamento da seção efetiva (9.8.2.1) e FLT (9.8.2.2)."""
    fy = fy_MPa * 1e3
    Wef, Ief = secao_efetiva_x(p, fy)
    Ney = math.pi**2 * E * p.Iy / Lb**2
    Nez = (math.pi**2 * E * p.Cw / Lb**2 + G * p.J) / p.r0**2
    Me = Cb * p.r0 * math.sqrt(Ney * Nez)
    l0 = math.sqrt(p.Wx * fy / Me)
    X = 1.0 if l0 <= 0.6 else (1.11 * (1 - 0.278 * l0**2) if l0 < 1.336 else 1 / l0**2)
    # Wc,ef calculado à tensão χ·fy
    Wc = secao_efetiva_x(p, X * fy)[0] if X < 1 else Wef
    Mflt = X * Wc * fy / GAMMA_M
    Mesc = Wef * fy / GAMMA_M
    Mrd = min(Mesc, Mflt)
    extra = []
    if p.D:
        dd = distorcional(p, "flexao", Lb)
        ld = math.sqrt(p.Wx * fy / dd["critico"])
        Mdist = chi_dist(ld) * p.Wx * fy / GAMMA_M
        Mrd = min(Mrd, Mdist)
        extra = [Step("Mdist (faixas finitas)", f"meia-onda {dd['Ld'] * 100:.0f} cm" + ("" if dd["distinto"] else " (sem mínimo distinto: meia-onda analítica)"),
                      dd["critico"], "kN·m", "9.8.2.3"),
                 Step("λdist / χdist", "√(W·fy/Mdist)", ld, f"/ {chi_dist(ld):.3f}", "9.8.2.3"),
                 Step("MRd (distorcional)", "χdist·W·fy/1,10", Mdist, "kN·m", "9.8.2.3")]
    passos = [Step("Wef / Ief (σ = fy)", "seção efetiva", Wef * 1e6, f"cm³ / {Ief * 1e8:.0f} cm⁴", "9.2"),
              Step("MRd (escoamento)", "Wef·fy/1,10", Mesc, "kN·m", "9.8.2.1"),
              Step("Me / λ0 / χFLT", "Cb·r0·√(Ney·Nez)", Me, f"kN·m / {l0:.3f} / {X:.3f}", "9.8.2.2"),
              Step("MRd (FLT)", "χ·Wc,ef·fy/1,10", Mflt, "kN·m", "9.8.2.2")] + extra
    return {"Mrd": Mrd, "Ief": Ief, "passos": passos}


def cortante(p: PerfilFrio, fy_MPa: float) -> dict:
    """VRd de alma sem enrijecedores transversais, kv = 5 (9.8.3)."""
    fy, t, h, kv = fy_MPa * 1e3, p.t, p.w_alma, 5.0
    lim = math.sqrt(E * kv / fy)
    if h / t <= 1.08 * lim:
        V = 0.6 * fy * h * t / GAMMA_M
    elif h / t <= 1.4 * lim:
        V = 0.65 * t**2 * math.sqrt(kv * fy * E) / GAMMA_M
    else:
        V = 0.905 * E * kv * t**3 / h / GAMMA_M
    return {"Vrd": V, "passos": [Step("VRd", "conforme h/t, kv = 5", V, "kN", "9.8.3")]}


def terca(p: PerfilFrio, fy_MPa: float, vao: float, espac: float, incl_pct: float, g: float, q: float,
          w_suc: float, tirantes: int = 1) -> dict:
    """Terça biapoiada. g, q em kN/m² (g e q por m² de cobertura/projeção); w_suc = sucção líquida (kN/m², > 0)."""
    th = math.atan(incl_pct / 100)
    pp = p.massa * 9.81 / 1000
    gl = g * espac + pp
    ql = q * espac * math.cos(th)
    wl = w_suc * espac
    Lb = vao / (tirantes + 1)

    def My(w):
        return w * Lb**2 / (10 if tirantes >= 2 else 8)
    f = flexao_x(p, fy_MPa, Lb)
    v = cortante(p, fy_MPa)
    fy = fy_MPa * 1e3
    My_rd = p.Wy * area_efetiva(p, fy) / p.A * fy / GAMMA_M
    combos = {"1,25G + 1,5Q": ((1.25 * gl + 1.5 * ql) * math.cos(th), (1.25 * gl + 1.5 * ql) * math.sin(th)),
              "1,0G − 1,4W (sucção)": (1.0 * gl * math.cos(th) - 1.4 * wl, 1.0 * gl * math.sin(th))}
    res = []
    for nome, (wn, wt) in combos.items():
        Mx, M_y, V = abs(wn) * vao**2 / 8, My(abs(wt)), abs(wn) * vao / 2
        u = Mx / f["Mrd"] + M_y / My_rd
        res.append({"combo": nome, "Mx": Mx, "My": M_y, "V": V, "util_M": u, "util_V": V / v["Vrd"]})
    d_g = 5 * (gl + ql) * math.cos(th) * vao**4 / (384 * E * f["Ief"])
    d_w = 5 * abs(wl - gl * math.cos(th)) * vao**4 / (384 * E * f["Ief"]) if wl > gl * math.cos(th) else 0.0
    lim_g, lim_w = vao / 180, vao / 120
    util = max(max(r["util_M"], r["util_V"]) for r in res)
    ok = util <= 1 and d_g <= lim_g and d_w <= lim_w
    passos = f["passos"] + v["passos"] + [
        Step("MRd,y (aprox. conservadora)", "Wy·(Aef/A)·fy/1,10", My_rd, "kN·m", ""),
        Step("Comprimento destravado Lb", "vão/(tirantes + 1), Cb = 1", Lb, "m", "")]
    passos += [Step(r["combo"], "Mx/MRx + My/MRy", r["util_M"], f"(Mx {r['Mx']:.2f}; My {r['My']:.2f} kN·m; V/VRd {r['util_V']:.2f})", "9.8") for r in res]
    passos += [Step("Flecha G+Q", "5wL⁴/(384·E·Ief)", d_g * 1e3, f"mm ≤ L/180 = {lim_g * 1e3:.1f}", "NBR 8800 Anexo C"),
               Step("Flecha sucção", "característica", d_w * 1e3, f"mm ≤ L/120 = {lim_w * 1e3:.1f}", "NBR 8800 Anexo C")]
    return {"ok": bool(ok), "util": util, "combos": res, "flecha": d_g * 1e3, "lim_flecha": lim_g * 1e3,
            "flecha_w": d_w * 1e3, "lim_w": lim_w * 1e3, "kg_m2": p.massa / espac, "Mrd": f["Mrd"], "passos": passos,
            "avisos": [AVISO_DIST, "Tirantes e fixação das telhas admitidos como travamento lateral e à torção nos pontos de tirante."]}


def tesoura(vao: float, h_apoio: float, incl_pct: float, paineis: int, espac: float, g: float, q: float,
            w_suc: float, banzo: PerfilFrio, diagonal: PerfilFrio, fy_MPa: float, Lt_inf: float | None = None) -> dict:
    """Tesoura de duas águas (diagonais tracionadas sob gravidade), biapoiada. paineis = nº por água."""
    if paineis < 2 or h_apoio <= 0:
        raise ValueError("Use ao menos 2 painéis por água e altura no apoio > 0.")
    n = 2 * paineis
    xs = np.linspace(0, vao, n + 1)
    inc = incl_pct / 100
    ys = [h_apoio + inc * min(x, vao - x) for x in xs]
    m = Model("tesoura")
    aco = Material("aço", E, 0.3)
    sb = Section(banzo.nome, banzo.A, banzo.Ix)
    sd = Section(diagonal.nome, diagonal.A, diagonal.Ix)
    for i, x in enumerate(xs):
        m.node(f"I{i}", float(x), 0.0)
        m.node(f"S{i}", float(x), float(ys[i]))
    grupos = {}

    def barra(eid, a, b, grupo):
        m.element(eid, a, b, aco, sd if grupo in ("diagonal", "montante") else sb, kind="truss")
        grupos[eid] = grupo
    for i in range(n):
        barra(f"BI{i}", f"I{i}", f"I{i+1}", "banzo inferior")
        barra(f"BS{i}", f"S{i}", f"S{i+1}", "banzo superior")
        if i < paineis:
            barra(f"D{i}", f"S{i}", f"I{i+1}", "diagonal")
        else:
            barra(f"D{i}", f"I{i}", f"S{i+1}", "diagonal")
    for i in range(n + 1):
        barra(f"M{i}", f"I{i}", f"S{i}", "montante")
    m.pinned("I0")
    m.roller(f"I{n}", "y")
    dx = vao / n
    th = math.atan(inc)
    # peso próprio, barra a barra
    for eid, e in m.elements.items():
        sec = diagonal if grupos[eid] in ("diagonal", "montante") else banzo
        peso = sec.massa * 9.81 / 1000 * m.length(e)
        m.load_node(e.ni, Fy=-peso / 2, case="G")
        m.load_node(e.nj, Fy=-peso / 2, case="G")
    for i in range(n + 1):
        trib = dx / 2 if i in (0, n) else dx           # largura em projeção
        incl_len = trib / math.cos(th)
        m.load_node(f"S{i}", Fy=-g * espac * incl_len, case="G")
        m.load_node(f"S{i}", Fy=-q * espac * trib, case="Q")
        F = w_suc * espac * incl_len
        sx = 0.0 if i == n / 2 else (-1.0 if i < n / 2 else 1.0)
        m.load_node(f"S{i}", Fx=F * math.sin(th) * sx, Fy=F * math.cos(th), case="W")
    combos = {"1,25G + 1,5Q": {"G": 1.25, "Q": 1.5}, "1,0G + 1,4W": {"G": 1.0, "W": 1.4}}
    R = {k: solve(m, factors=f) for k, f in combos.items()}
    fy = fy_MPa * 1e3
    pior, cache = {}, {}
    for eid, e in m.elements.items():
        grupo = grupos[eid]
        sec = diagonal if grupo in ("diagonal", "montante") else banzo
        L = m.length(e)
        for nome, r in R.items():
            N = float(r.elements[eid].N(L / 2))
            if N >= 0:
                Nrd, esb, lim = sec.A * fy / GAMMA_M, L / min(sec.rx, sec.ry), 300
            else:
                Ly = max(Lt_inf or L, L) if grupo == "banzo inferior" else L
                chave = (sec.nome, round(L, 4), round(Ly, 4))
                if chave not in cache:
                    cache[chave] = compressao(sec, fy_MPa, L, Ly, Ly)
                Nrd, esb, lim = cache[chave]["Nrd"], cache[chave]["esbeltez"], 200
            u = abs(N) / Nrd
            ok = u <= 1 and esb <= lim
            item = pior.setdefault(grupo, {"grupo": grupo, "util": -1.0, "ok": True, "esbeltez": 0.0, "perfil": sec.nome})
            item["ok"] = item["ok"] and ok
            item["esbeltez"] = max(item["esbeltez"], esb)
            if u > item["util"]:
                item.update(util=u, N=N, Nrd=Nrd, combo=nome, L=L, barra=eid)
    serv = solve(m, factors={"G": 1.0, "Q": 1.0})
    flecha = max(-serv.displacement(f"I{i}")[1] for i in range(n + 1))
    reac = {k: float(r.reaction("I0")[1]) for k, r in R.items()}
    peso = sum((diagonal if grupos[i] in ("diagonal", "montante") else banzo).massa * m.length(e) for i, e in m.elements.items())
    ok = all(v["ok"] for v in pior.values()) and flecha <= vao / 250
    passos = [Step(v["grupo"], f"N/NRd — {v['perfil']}, barra {v['barra']}, {v['combo']}", v["util"],
                   f"(N {v['N']:.1f} / NRd {v['Nrd']:.1f} kN; KL/r {v['esbeltez']:.0f})", "9.6 / 9.7") for v in pior.values()]
    passos += [Step("Flecha G+Q", "análise de treliça", flecha * 1e3, f"mm ≤ L/250 = {vao / 250 * 1e3:.1f}", "NBR 8800 Anexo C"),
               Step("Peso da tesoura", "Σ massa × comprimento", peso, "kg", "")]
    coords = {k: (nd.x, nd.y) for k, nd in m.nodes.items()}
    barras = [{"id": i, "a": coords[e.ni], "b": coords[e.nj], "grupo": grupos[i],
               "N": float(R["1,25G + 1,5Q"].elements[i].N(m.length(e) / 2))} for i, e in m.elements.items()]
    return {"ok": bool(ok), "grupos": list(pior.values()), "flecha": flecha * 1e3, "lim_flecha": vao / 250 * 1e3,
            "reacoes": reac, "peso": peso, "barras": barras, "passos": passos,
            "avisos": [AVISO_DIST, "Barras biarticuladas, cargas nos nós; banzo comprimido: terças em todos os nós.",
                       "Ligações e seção líquida não verificadas (veja a aba Ligações para parafusos e placas)."]}
