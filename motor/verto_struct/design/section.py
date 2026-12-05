"""Seção de concreto armado por fibras — flexão composta normal e oblíqua no ELU (17.2).

Hipóteses (17.2.2): seções planas; aderência perfeita; resistência à tração do concreto desprezada;
concreto com diagrama parábola-retângulo (8.2.10.1, com ηc da NBR 6118:2023); aço elastoplástico;
domínios de deformação com polos A (εs = −εsu na barra mais tracionada), B (εc = εcu na fibra mais
comprimida) e C (εc2 à distância (1 − εc2/εcu)·h da borda comprimida).

Convenções: coordenadas (x, y) no plano da seção, origem no centroide bruto; compressão POSITIVA
(N > 0 compressão). Mx = Σ σ·A·y (comprime o lado +y), My = Σ σ·A·x (comprime o lado +x).
Unidades: kN, m.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .materials import Concrete, Steel, bar_area


def _point_in_poly(px, py, poly):
    x, y = poly[:, 0], poly[:, 1]
    inside = np.zeros(px.shape, bool)
    j = len(poly) - 1
    for i in range(len(poly)):
        cond = ((y[i] > py) != (y[j] > py)) & (px < (x[j] - x[i]) * (py - y[i]) / (y[j] - y[i] + 1e-300) + x[i])
        inside ^= cond
        j = i
    return inside


@dataclass
class RCSection:
    concrete: Concrete
    steel: Steel
    polygon: np.ndarray                          # contorno do concreto (anti-horário), coordenadas de entrada
    bars: list = field(default_factory=list)     # [(x, y, área m²)] nas coordenadas de entrada
    n_fib: int = 60
    name: str = ""

    def __post_init__(self):
        poly = np.asarray(self.polygon, float)
        xmin, ymin = poly.min(axis=0)
        xmax, ymax = poly.max(axis=0)
        nx = ny = self.n_fib
        dx, dy = (xmax - xmin) / nx, (ymax - ymin) / ny
        gx, gy = np.meshgrid(xmin + dx * (np.arange(nx) + 0.5), ymin + dy * (np.arange(ny) + 0.5))
        gx, gy = gx.ravel(), gy.ravel()
        m = _point_in_poly(gx, gy, poly)
        cx, cy, a = gx[m], gy[m], np.full(m.sum(), dx * dy)
        self.Ac = float(a.sum())
        self.xc0, self.yc0 = float((cx * a).sum() / self.Ac), float((cy * a).sum() / self.Ac)
        self._cx, self._cy, self._ca = cx - self.xc0, cy - self.yc0, a
        self._poly = poly - (self.xc0, self.yc0)
        self._set_bars(self.bars)

    def _set_bars(self, bars):
        self.bars = list(bars)
        if bars:
            b = np.array(bars, float)
            self._bx, self._by, self._ba = b[:, 0] - self.xc0, b[:, 1] - self.yc0, b[:, 2]
        else:
            self._bx = self._by = self._ba = np.zeros(0)

    @property
    def As(self):
        return float(self._ba.sum())

    def scaled(self, s: float) -> "RCSection":
        """Cópia com áreas das barras multiplicadas por s (mesmo arranjo)."""
        import copy
        c = copy.copy(self)
        c._ba = self._ba * s
        c.bars = [(x, y, a * s) for x, y, a in self.bars]
        return c

    # ---------------- construtores
    @classmethod
    def rectangular(cls, b, h, concrete, steel, cover_to_bar_center, n_x=2, n_y=2, phi_mm=16.0, **kw):
        """Retangular b (x) × h (y), barras distribuídas no contorno: n_x por face horizontal e n_y por
        face vertical (contando os cantos). cover_to_bar_center = cobrimento + φt + φ/2."""
        d = cover_to_bar_center
        bars = []
        xs = np.linspace(-b / 2 + d, b / 2 - d, n_x)
        ys = np.linspace(-h / 2 + d, h / 2 - d, n_y)
        A = bar_area(phi_mm)
        for x in xs:
            bars += [(x, -h / 2 + d, A), (x, h / 2 - d, A)]
        for y in ys[1:-1]:
            bars += [(-b / 2 + d, y, A), (b / 2 - d, y, A)]
        poly = [(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]
        return cls(concrete, steel, np.array(poly), bars, **kw)

    # ---------------- integração
    def _strains(self, u, x):
        """Deformações (compressão +) nas fibras e barras para direção u (para o lado comprimido) e
        profundidade x da LN medida a partir da fibra de concreto mais comprimida."""
        c = self.concrete
        pc = self._cx * u[0] + self._cy * u[1]
        pb = self._bx * u[0] + self._by * u[1]
        polyp = self._poly @ u
        top, bot = polyp.max(), polyp.min()
        h_u = top - bot
        d_u = top - (pb.min() if len(pb) else bot)
        x_ab = c.eps_cu / (c.eps_cu + self.steel.eps_su) * d_u
        if x <= x_ab:                                    # polo A
            phi = self.steel.eps_su / (d_u - x)
            f = lambda p: phi * (p - (top - x))
        elif x <= h_u:                                   # polo B
            phi = c.eps_cu / x
            f = lambda p: phi * (p - (top - x))
        else:                                            # polo C
            cc = (1 - c.eps_c2 / c.eps_cu) * h_u
            phi = c.eps_c2 / (x - cc)
            f = lambda p: c.eps_c2 + phi * (p - (top - cc))
        return f(pc), f(pb)

    def forces(self, u, x):
        ec, eb = self._strains(u, x)
        sc = self.concrete.stress(ec)
        sb = self.steel.stress(eb) - self.concrete.stress(eb)        # desconta concreto deslocado
        N = (sc * self._ca).sum() + (sb * self._ba).sum()
        Mx = (sc * self._ca * self._cy).sum() + (sb * self._ba * self._by).sum()
        My = (sc * self._ca * self._cx).sum() + (sb * self._ba * self._bx).sum()
        return N, Mx, My

    def N_limits(self):
        """(N mínimo — tração pura, N máximo — compressão uniforme εc2)."""
        Nt = -self.steel.fyd * self.As
        Nc = self.concrete.sigma_cd * self.Ac + (self.steel.stress(self.concrete.eps_c2) - self.concrete.sigma_cd) * self.As
        return Nt, float(Nc)

    def _x_for_N(self, u, Nd):
        size = np.ptp(self._poly @ u)
        lo, hi = -0.5 * size, 2.0 * size                      # intervalo inicial; expande até -50·h e 1e4·h
        Nlo, Nhi = self.forces(u, lo)[0], self.forces(u, hi)[0]
        while Nlo > Nd and lo > -50 * size:
            hi, Nhi = lo, Nlo
            lo = max(lo * 4, -50 * size)
            Nlo = self.forces(u, lo)[0]
        while Nhi < Nd and hi < 1e4 * size:
            lo, Nlo = hi, Nhi
            hi = min(hi * 8, 1e4 * size)
            Nhi = self.forces(u, hi)[0]
        if not Nlo - 1e-9 <= Nd <= Nhi + 1e-9:
            return None
        # regula falsi (Illinois) com salvaguarda por bissecção: N(x) é crescente em x
        flo, fhi = Nlo - Nd, Nhi - Nd
        tolN = 1e-9 * max(abs(Nhi), abs(Nlo), 1.0)
        lado = 0
        for _ in range(200):
            if fhi - flo > 0 and (hi - lo) < 0.5 * size * 50:
                mid = hi - fhi * (hi - lo) / (fhi - flo)
                if not lo < mid < hi:
                    mid = 0.5 * (lo + hi)
            else:
                mid = 0.5 * (lo + hi)
            fm = self.forces(u, mid)[0] - Nd
            if abs(fm) <= tolN or hi - lo < 1e-9 * size:
                return mid
            if fm < 0:
                lo, flo = mid, fm
                if lado == -1:
                    fhi *= 0.5
                lado = -1
            else:
                hi, fhi = mid, fm
                if lado == 1:
                    flo *= 0.5
                lado = 1
        return 0.5 * (lo + hi)

    def moment_capacity(self, Nd: float, angle: float):
        """Momento resistente (MRx, MRy) para N = Nd com LN de normal na direção 'angle' (rad)."""
        u = np.array([math.cos(angle), math.sin(angle)])
        x = self._x_for_N(u, Nd)
        if x is None:
            return None
        _, Mx, My = self.forces(u, x)
        return Mx, My, x

    def check(self, Nd: float, Mxd: float, Myd: float, n_angles: int = 48) -> dict:
        """Verifica (Nd, Mxd, Myd). Retorna fator de utilização η = |Md| / |MRd| na mesma direção
        (η ≤ 1 atende) e os momentos resistentes. Nd > 0 compressão."""
        Nt, Nc = self.N_limits()
        if not Nt <= Nd <= Nc:
            return {"eta": float("inf"), "ok": False, "motivo": "Nd fora da faixa resistente", "NRd_max": Nc}
        Md = math.hypot(Mxd, Myd)
        if Md < 1e-12:
            return {"eta": max(Nd / Nc, Nd / Nt if Nd < 0 else 0), "ok": Nd <= Nc, "MRx": 0.0, "MRy": 0.0,
                    "NRd_max": Nc}
        target = math.atan2(Myd, Mxd)                          # ângulo do vetor (Mx, My)
        angs = np.linspace(0, 2 * math.pi, n_angles, endpoint=False)
        res = [self.moment_capacity(Nd, a) for a in angs]
        diff = lambda m: (math.atan2(m[1], m[0]) - target + math.pi) % (2 * math.pi) - math.pi
        best = None
        for i in range(n_angles):
            m0, m1 = res[i], res[(i + 1) % n_angles]
            d0, d1 = diff(m0), diff(m1)
            if d0 == 0:
                best = (angs[i], m0)
                break
            if d0 * d1 < 0 and abs(d0 - d1) < math.pi:
                a0, a1 = angs[i], angs[i] + 2 * math.pi / n_angles
                for _ in range(40):
                    if a1 - a0 < 2e-5:
                        break
                    am = 0.5 * (a0 + a1)
                    mm = self.moment_capacity(Nd, am)
                    if diff(mm) * d0 > 0:
                        a0, d0 = am, diff(mm)
                    else:
                        a1 = am
                best = (0.5 * (a0 + a1), self.moment_capacity(Nd, 0.5 * (a0 + a1)))
                break
        if best is None:
            raise RuntimeError("Não foi possível encontrar a direção da linha neutra.")
        MR = math.hypot(best[1][0], best[1][1])
        eta = Md / MR
        return {"eta": eta, "ok": eta <= 1.0, "MRx": best[1][0], "MRy": best[1][1], "x_LN": best[1][2],
                "angulo_LN_graus": math.degrees(best[0]), "NRd_max": Nc}

    def interaction(self, angle: float = math.pi / 2, n: int = 60):
        """Pontos (N, M) do diagrama de interação para a direção 'angle' (π/2 → Mx)."""
        u = np.array([math.cos(angle), math.sin(angle)])
        size = np.ptp(self._poly @ u)
        xs = np.concatenate([-np.geomspace(50 * size, 1e-3 * size, n // 3), np.linspace(0, 1.0 * size, n // 3),
                             size + np.geomspace(1e-3 * size, 1e3 * size, n // 3)])
        pts = [self.forces(u, x) for x in xs]
        return np.array([(p[0], p[1] * u[1] + p[2] * u[0]) for p in pts])


def design_scale(section: RCSection, Nd, Mxd, Myd, s_max: float = 50.0, n_angles: int = 48, tol: float = 5e-4) -> dict:
    """Fator s sobre as áreas das barras do arranjo para η = 1 (área mínima necessária, mesmo arranjo)."""
    def eta(s):
        return section.scaled(s).check(Nd, Mxd, Myd, n_angles=n_angles)["eta"]
    lo, hi = 1e-4, s_max
    if eta(hi) > 1:
        return {"ok": False, "motivo": "Seção insuficiente mesmo com armadura máxima testada."}
    if eta(lo) <= 1:
        return {"ok": True, "s": lo, "As": section.As * lo}
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if eta(mid) > 1:
            lo = mid
        else:
            hi = mid
        if hi / lo < 1 + tol:
            break
    return {"ok": True, "s": hi, "As": section.As * hi}


def moment_for_curvature(section: RCSection, Nd: float, kappa: float, angle: float = math.pi / 2,
                         stress_factor: float = 1.0):
    """M para curvatura κ [1/m] e normal Nd (relação M, N, 1/r), plano de flexão definido por 'angle'.

    stress_factor multiplica o diagrama do concreto (1,0 = diagrama de cálculo 0,85·ηc·fcd).
    Retorna (M, ε_c,máx, ε_s,mín) ou None se não houver ε0 que equilibre Nd dentro dos limites últimos.
    """
    u = np.array([math.cos(angle), math.sin(angle)])
    pc = section._cx * u[0] + section._cy * u[1]
    pb = section._bx * u[0] + section._by * u[1]
    c, s = section.concrete, section.steel

    def N_of(e0):
        ec, eb = e0 + kappa * pc, e0 + kappa * pb
        sc = c.stress(ec) * stress_factor
        sb = s.stress(eb) - c.stress(eb) * stress_factor
        return (sc * section._ca).sum() + (sb * section._ba).sum(), ec, eb, sc, sb

    lo, hi = -0.02, 0.01
    if not N_of(lo)[0] <= Nd <= N_of(hi)[0]:
        return None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if N_of(mid)[0] < Nd:
            lo = mid
        else:
            hi = mid
    N, ec, eb, sc, sb = N_of(0.5 * (lo + hi))
    M = (sc * section._ca * pc).sum() + (sb * section._ba * pb).sum()
    return M, float(ec.max()), float(eb.min()) if len(eb) else 0.0


def m_n_1r_curve(section: RCSection, Nd: float, angle: float = math.pi / 2, stress_factor: float = 1.0,
                 n: int = 80):
    """Curva (1/r, M) para N = Nd até atingir εcu no concreto ou εsu no aço."""
    c, s = section.concrete, section.steel
    size = np.ptp(section._poly @ np.array([math.cos(angle), math.sin(angle)]))
    pts = [(0.0, 0.0)]
    for k in np.linspace(1e-6, 0.03 / size, n):
        r = moment_for_curvature(section, Nd, k, angle, stress_factor)
        if r is None or r[1] > c.eps_cu or r[2] < -s.eps_su:
            break
        pts.append((k, r[0]))
    return np.array(pts)
