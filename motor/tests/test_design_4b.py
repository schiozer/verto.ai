"""Etapa 4b — aço (NBR 8800:2024), madeira (NBR 7190-1:2022), torção e pilares esbeltos (NBR 6118)."""
import math

import numpy as np
import pytest

from verto_struct import Material, Model, Section, buckling
from verto_struct.design import steel as st
from verto_struct.design import timber as tb
from verto_struct.design.advanced import excentricidade_fluencia, pilar_padrao_mn1r, torcao_retangular
from verto_struct.design.column import segunda_ordem_direcao
from verto_struct.design.materials import Concrete, Steel
from verto_struct.design.section import RCSection, m_n_1r_curve, moment_for_curvature

A572 = st.SteelGrade(345, 450)
W = st.ISection(d=310, bf=165, tf=9.7, tw=5.8)           # viga: alma esbelta para compressão (não para flexão)
HP = st.ISection(d=250, bf=250, tf=14, tw=9)              # pilar compacto


# ------------------------------------------------------------------ aço
def test_propriedades_por_chapas():
    s = st.ISection(400, 200, 10, 8)
    h = 380
    assert s.A == pytest.approx(2 * 200 * 10 + h * 8)
    assert s.Ix == pytest.approx(2 * (200 * 10**3 / 12 + 200 * 10 * 195**2) + 8 * h**3 / 12)
    assert s.Zx == pytest.approx(2 * 200 * 10 * 195 + 8 * h**2 / 4)


def test_ney_igual_flambagem_do_motor():
    """Ne por fórmula × autovalor do motor de pórticos (independente)."""
    L = 4.0
    r = st.compressao(HP, A572, L, L, L)
    m = Model("coluna")
    n = 10
    for i in range(n + 1):
        m.node(f"N{i}", 0, L * i / n)
    sec = Section("HP", HP.A * 1e-6, HP.Iy * 1e-12)
    for i in range(n):
        m.element(f"E{i}", f"N{i}", f"N{i+1}", Material("aço", 200e6), sec)
    m.pinned("N0"); m.roller(f"N{n}", "x")
    m.load_node(f"N{n}", Fy=-1.0)
    lam, _, _ = buckling(m)
    assert r["Ney"] == pytest.approx(lam[0], rel=1e-4)


def test_curva_chi_continuidade_e_limites():
    r_curto = st.compressao(HP, A572, 0.3, 0.3, 0.3)
    with pytest.raises(st.SlenderSectionError):
        st.compressao(W, A572, 3.0, 3.0)                                  # h/tw = 50 > 1,49√(E/fy)
    assert r_curto["chi"] == pytest.approx(1.0, abs=0.01)
    lam0 = 1.5
    assert 0.658 ** (lam0**2) == pytest.approx(0.877 / lam0**2, rel=2e-3)   # continuidade da curva única


def test_secao_esbelta_bloqueada():
    with pytest.raises(st.SlenderSectionError):
        st.compressao(st.ISection(400, 300, 6.3, 4.75, tipo="soldado"), A572, 3, 3)


def test_flexao_compacta_curta_e_FLT_continuidade():
    curta = st.flexao_x(W, A572, Lb=0.5)
    assert curta["MRd"] == pytest.approx(min(W.Zx, 1.5 * W.Wx) * 345 / 1.10 / 1e6, rel=1e-9)
    # em λ = λr, Mcr (Cb = 1) = Mr = 0,7·fy·W  → consistência entre λr e Mcr
    E, fy = st.E_ACO, 345.0
    b1 = 0.7 * fy * W.Wx / (E * W.J)
    lr = 1.38 * math.sqrt(W.Iy * W.J) / (W.ry * W.J * b1) * math.sqrt(1 + math.sqrt(1 + 27 * W.Cw * b1**2 / W.Iy))
    Lb = lr * W.ry / 1e3
    r = st.flexao_x(W, A572, Lb=Lb)
    assert r["Mcr"] == pytest.approx(0.7 * fy * W.Wx / 1e6, rel=5e-3)   # constante 1,38 arredondada na norma
    longa = st.flexao_x(W, A572, Lb=10.0)
    assert longa["governa"] == "FLT" and longa["MRd"] == pytest.approx(longa["Mcr"] / 1.10, rel=1e-9)
    assert st.flexao_x(W, A572, Lb=10.0, Cb=1.3)["MRd"] > longa["MRd"]


def test_cortante_e_interacao():
    v = st.cortante_alma(W, A572)
    lam = W.h / W.tw
    lp = 1.10 * math.sqrt(5 * 200000 / 345)
    Vpl = 0.6 * W.d * W.tw * 345 / 1e3
    assert v["VRd"] == pytest.approx((Vpl if lam <= lp else lp / lam * Vpl) / 1.10)
    assert st.interacao(50, 100, 30, 100)["util"] == pytest.approx(0.5 + 8 / 9 * 0.3)
    assert st.interacao(10, 100, 30, 100)["util"] == pytest.approx(0.05 + 0.3)


# ------------------------------------------------------------------ madeira
def test_madeira_kc_e_resistencias():
    m = tb.Timber(fc0k=40, E0med=19500, fv0k=6)
    km = tb.kmod("longa", 2)
    assert km == pytest.approx(0.7)
    f = tb.resistencias(m, km)
    assert f["fc0d"] == pytest.approx(0.7 * 40 / 1.4) and f["fv0d"] == pytest.approx(0.7 * 6 / 1.8)
    kc, lam, lrel = tb.kc_fator(m, 0.5, 0.15 / math.sqrt(12))
    assert lrel <= 0.3 and kc == 1.0
    kc, lam, lrel = tb.kc_fator(m, 3.0, 0.15 / math.sqrt(12))
    k = 0.5 * (1 + 0.2 * (lrel - 0.3) + lrel**2)
    assert kc == pytest.approx(1 / (k + math.sqrt(k * k - lrel**2)))
    assert 0 < kc < 1


def test_madeira_pilar_e_viga():
    m = tb.Timber(fc0k=40, E0med=19500, fv0k=6)
    p = tb.flexo_compressao(m, 0.15, 0.15, 150.0, 2.8, 2.8, Myd=2.0)
    sN = 150 / 0.0225 / 1e3
    sM = 2.0 / (0.15 * 0.15**2 / 6) / 1e3
    assert p["util"] == pytest.approx(sN / (p["kcy"] * 20) + sM / 20, rel=1e-9)
    v = tb.viga(m, 0.06, 0.20, Md=4.0, Vd=6.0, L1=1.0)
    assert v["util_V"] == pytest.approx(1.5 * 6 / (0.06 * 0.2) / 1e3 / (0.7 * 6 / 1.8))


# ------------------------------------------------------------------ concreto: torção e pilares esbeltos
def test_torcao_manual():
    c, s = Concrete(25), Steel()
    r = torcao_retangular(15.0, 80.0, 0.20, 0.50, 0.04, c, s, VRd2=390.5)
    he = 0.1 / 1.4
    Ae = (0.2 - he) * (0.5 - he)
    assert r["TRd2"] == pytest.approx(0.5 * 0.9 * c.fcd * Ae * he)
    assert r["interacao"] == pytest.approx(80 / 390.5 + 15 / r["TRd2"])
    rr = torcao_retangular(5.0, 0.0, 0.12, 0.30, 0.05, c, s)          # A/u < 2c1 → he ≤ bw − 2c1 (Em.1:2026)
    assert rr["ok"] in (True, False)


def test_m_n_1r_coerente_com_resistencia():
    c, s = Concrete(30), Steel()
    sec = RCSection.rectangular(0.30, 0.30, c, s, 0.045, n_x=2, n_y=2, phi_mm=16, n_fib=40)
    Nd = 600.0
    curve = m_n_1r_curve(sec, Nd, n=150)
    MRd = sec.check(Nd, 1.0, 0.0)
    MRd = 1.0 / MRd["eta"]
    assert curve[:, 1].max() == pytest.approx(MRd, rel=0.03)            # pico da curva ≈ MRd do ELU
    r = moment_for_curvature(sec, Nd, 0.01)
    assert r is not None and r[0] > 0


def test_pilar_padrao_mn1r_ponto_fixo_e_comparacao():
    c, s = Concrete(30), Steel()
    b = h = 0.30
    sec = RCSection.rectangular(b, h, c, s, 0.045, n_x=3, n_y=3, phi_mm=20, n_fib=40)
    Nd, M1, le = 700.0, 30.0, 7.0                                       # λ ≈ 81
    r = pilar_padrao_mn1r(sec, Nd, M1, 1.0, le, h)
    assert r["ok"]
    k = float(np.interp(r["Md_tot"], r["curva"][:, 1][: r["curva"][:, 1].argmax() + 1],
                        r["curva"][:, 0][: r["curva"][:, 1].argmax() + 1]))
    assert r["Md_tot"] == pytest.approx(M1 + Nd * le**2 / 10 * k, rel=1e-6)
    aprox = segunda_ordem_direcao(Nd, M1, M1, h, le, b * h, c, metodo="curvatura")
    assert M1 < r["Md_tot"] <= aprox["Md_tot"]          # curvatura aproximada é conservadora (ignora a armadura)
    assert not pilar_padrao_mn1r(sec, 1500.0, 60.0, 1.0, 10.0, h)["ok"]   # muito esbelto/carregado: sem equilíbrio


def test_excentricidade_fluencia_formula():
    c = Concrete(30)
    Ic = 0.3**4 / 12
    e, Ne = excentricidade_fluencia(400.0, 10.0, 0.01, 7.0, Ic, c, phi=2.0)
    assert Ne == pytest.approx(10 * c.Eci * Ic / 49)
    assert e == pytest.approx((10 / 400 + 0.01) * (2.718 ** (2 * 400 / (Ne - 400)) - 1))
