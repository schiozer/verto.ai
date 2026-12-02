"""Etapa 4 — dimensionamento NBR 6118:2023: materiais, flexão, cortante, ELS, pilares, lajes, punção, combinações."""
import math

import numpy as np
import pytest

from verto_struct.design.beam import (as_min_flexao, cortante_modelo1, estadio2_retangular, fissuracao, flecha,
                                      flexao_retangular, xi_fluencia)
from verto_struct.design.column import alpha_b, lambda_1, pilar_retangular, segunda_ordem_direcao
from verto_struct.design.combos import Action, elu_normais, els
from verto_struct.design.materials import Concrete, Steel, bar_area
from verto_struct.design.section import RCSection, design_scale
from verto_struct.design.slab import armadura_laje, coef_K, puncao_pilar_interno

C25, C60, CA50 = Concrete(25), Concrete(60), Steel()


def test_materiais_c25_c60():
    assert C25.fcd_MPa == pytest.approx(25 / 1.4)
    assert C25.fctm_MPa == pytest.approx(0.3 * 25 ** (2 / 3))
    assert C25.Eci_MPa == pytest.approx(28000.0)
    assert C25.Ecs_MPa == pytest.approx((0.8 + 0.2 * 25 / 80) * 28000.0)
    assert C25.eta_c == 1.0
    assert Concrete(50).eta_c == pytest.approx(0.93, abs=5e-3)          # tabela de ηc (8.2.10.1)
    assert Concrete(60).eta_c == pytest.approx(0.87, abs=5e-3)
    assert Concrete(70).eta_c == pytest.approx(0.83, abs=5e-3)
    assert C60.eps_c2 == pytest.approx((2 + 0.085 * 10**0.53) * 1e-3)
    assert C60.eps_cu == pytest.approx((2.6 + 35 * 0.3**4) * 1e-3)
    assert C60.lam == pytest.approx(0.775) and C60.alpha_c == pytest.approx(0.85 * 0.95)
    assert CA50.fyd_MPa == pytest.approx(434.78, rel=1e-4)


@pytest.mark.parametrize("kmd,kx,kz", [(0.10, 0.1569, 0.9372), (0.20, 0.3405, 0.8638), (0.05, 0.0758, 0.9697)])
def test_tabela_kmd(kmd, kx, kz):
    """Coeficientes adimensionais clássicos (C ≤ 50, bloco 0,85·0,8): KMD = 0,68·KX − 0,272·KX²."""
    bw, d = 0.20, 0.45
    Md = kmd * bw * d**2 * C25.fcd
    r = flexao_retangular(Md, bw, 0.50, d, C25, CA50)
    assert r["x_d"] == pytest.approx(kx, abs=2e-4)
    As_calc = Md / (CA50.fyd * kz * d)
    assert r["As"] == pytest.approx(max(As_calc, as_min_flexao(C25, CA50, bw, 0.5)[0]), rel=2e-3)


@pytest.mark.parametrize("fck", [25, 40, 60, 80])
def test_flexao_bloco_vs_fibras(fck):
    """As do bloco retangular, verificada pelo modelo de fibras (parábola-retângulo, ηc): MRd ≈ Md (±3 %)."""
    c = Concrete(fck)
    bw, h, d, Md = 0.25, 0.60, 0.55, 0.18 * 0.25 * 0.55**2 * c.fcd * c.eta_c
    r = flexao_retangular(Md, bw, h, d, c, CA50)
    sec = RCSection(c, CA50, np.array([(-bw / 2, -h / 2), (bw / 2, -h / 2), (bw / 2, h / 2), (-bw / 2, h / 2)]),
                    [(0.0, -h / 2 + (h - d), r["As"])], n_fib=80)
    MRd = sec.check(0.0, Md, 0.0)
    assert 0.97 <= 1 / MRd["eta"] <= 1.03


def test_armadura_dupla_equilibrio():
    bw, h, d, dl = 0.20, 0.50, 0.45, 0.05
    Md = 0.35 * bw * d**2 * C25.fcd
    r = flexao_retangular(Md, bw, h, d, C25, CA50, d_linha=dl)
    assert r["As2"] > 0 and r["x_d"] == pytest.approx(0.45)
    x = 0.45 * d
    sig = C25.sigma_rect
    Rc = sig * bw * 0.8 * x
    eps2 = C25.eps_cu * (x - dl) / x
    sig2 = min(CA50.Es * eps2, CA50.fyd) - sig
    assert r["As"] * CA50.fyd == pytest.approx(Rc + r["As2"] * sig2, rel=1e-9)                       # ΣF = 0
    assert Md == pytest.approx(Rc * (d - 0.4 * x) + r["As2"] * sig2 * (d - dl), rel=1e-9)            # ΣM = 0


def test_viga_T_vs_fibras():
    bw, h, d, bf, hf = 0.20, 0.60, 0.55, 0.80, 0.10
    Md = 600.0
    r = flexao_retangular(Md, bw, h, d, C25, CA50, bf=bf, hf=hf)
    poly = np.array([(-bw / 2, 0), (bw / 2, 0), (bw / 2, h - hf), (bf / 2, h - hf), (bf / 2, h), (-bf / 2, h),
                     (-bf / 2, h - hf), (-bw / 2, h - hf)])
    sec = RCSection(C25, CA50, poly, [(0.0, h - d, r["As"])], n_fib=120)
    assert 0.97 <= 1 / sec.check(0.0, Md, 0.0)["eta"] <= 1.04


def test_cortante_modelo1_calculo_manual():
    bw, d, Vsd = 0.20, 0.45, 150.0
    r = cortante_modelo1(Vsd, bw, d, C25, CA50)
    VRd2 = 0.27 * (1 - 25 / 250) * C25.fcd * bw * d
    Vc = 0.6 * C25.fctd * bw * d
    assert r["VRd2"] == pytest.approx(VRd2) and r["Vc"] == pytest.approx(Vc)
    assert r["Asw_s_cm2_m"] == pytest.approx((Vsd - Vc) / (0.9 * d * 434782.6) * 1e4, rel=1e-6)
    r0 = cortante_modelo1(30.0, bw, d, C25, CA50)
    assert r0["Asw_s_cm2_m"] == pytest.approx(0.2 * C25.fctm_MPa / 500 * bw * 1e4, rel=1e-9)
    assert not cortante_modelo1(450.0, bw, d, C25, CA50)["ok"]


def test_estadio2_equilibrio_e_fissuracao():
    bw, h, d, As = 0.20, 0.50, 0.45, 3 * bar_area(16)
    x, I2, ae = estadio2_retangular(bw, d, As, C25, CA50)
    assert bw * x**2 / 2 == pytest.approx(ae * As * (d - x), rel=1e-12)
    f = fissuracao(60.0, bw, h, d, As, 16, C25, CA50, caa=2)
    sig = ae * 60.0 * (d - x) / I2 / 1e3
    assert f["sigma_s_MPa"] == pytest.approx(sig)
    assert 0 < f["wk_mm"] < 0.5


def test_flecha_branson_e_fluencia():
    assert xi_fluencia(80) == 2.0
    assert xi_fluencia(1) == pytest.approx(0.68 * 0.996)
    bw, h, d, As = 0.20, 0.50, 0.45, 3 * bar_area(16)
    r = flecha(0.005, 5.0, bw, h, d, As, C25, CA50, vao=6.0)               # Ma < Mr: não fissurada
    assert r["Ieq"] == pytest.approx(r["Ic"]) and r["a_imediata_mm"] == pytest.approx(5.0)
    assert r["alpha_f"] == pytest.approx(2 - 0.68 * 0.996)
    r2 = flecha(0.005, 80.0, bw, h, d, As, C25, CA50, vao=6.0)             # fissurada
    assert r2["Ieq"] < r2["Ic"] and r2["a_imediata_mm"] > 5.0


# ------------------------------------------------------------------ seção por fibras
def test_compressao_pura_e_simetria():
    b = h = 0.40
    sec = RCSection.rectangular(b, h, C25, CA50, 0.045, n_x=3, n_y=3, phi_mm=16)
    Nt, Nc = sec.N_limits()
    As = sec.As
    assert Nc == pytest.approx(C25.sigma_cd * b * h + (CA50.Es * 2e-3 - C25.sigma_cd) * As, rel=1e-9)
    assert Nt == pytest.approx(-CA50.fyd * As)
    r = sec.check(800.0, 60.0, 60.0)
    assert r["MRx"] == pytest.approx(r["MRy"], rel=1e-6)                   # seção e armadura simétricas


def test_fibras_vs_integral_analitica_parabola_retangulo():
    """Dominio 3/4 (polo B), retângulo sem armadura: Rc = 0,8095·σcd·b·x a 0,416x da borda (C ≤ 50)."""
    b, h = 0.30, 0.60
    sec = RCSection(C25, CA50, np.array([(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]),
                    [(0.0, -h / 2 + 0.05, 1e-12)], n_fib=400)
    x = 0.25
    N, Mx, _ = sec.forces(np.array([0.0, 1.0]), x)
    Rc = (1 - 2 / 10.5) * C25.sigma_cd * b * x
    yR = h / 2 - x * (1 - (0.5 - (2 / 3.5) ** 2 / 12) / (1 - (2 / 3.5) / 3))
    assert N == pytest.approx(Rc, rel=1e-3)
    assert Mx == pytest.approx(Rc * yR, rel=2e-3)


def test_design_scale_iguala_utilizacao():
    sec = RCSection.rectangular(0.25, 0.50, C25, CA50, 0.045, n_x=2, n_y=3, phi_mm=10)
    r = design_scale(sec, 900.0, 120.0, 25.0)
    assert r["ok"]
    assert sec.scaled(r["s"]).check(900.0, 120.0, 25.0)["eta"] == pytest.approx(1.0, abs=2e-3)


# ------------------------------------------------------------------ pilares
def test_alpha_b_lambda1():
    assert alpha_b(100, 50) == pytest.approx(0.8)
    assert alpha_b(100, -100) == pytest.approx(0.4)
    assert alpha_b(100, 0, tipo="balanco") == pytest.approx(0.85)
    assert lambda_1(0.0, 1.0) == 35.0 and lambda_1(5.0, 0.4) == 90.0


def test_segunda_ordem_metodos():
    Nd, h, le, Ac = 1200.0, 0.20, 3.0, 0.20 * 0.50
    r1 = segunda_ordem_direcao(Nd, 20.0, 20.0, h, le, Ac, C25, metodo="curvatura")
    r2 = segunda_ordem_direcao(Nd, 20.0, 20.0, h, le, Ac, C25, metodo="kappa")
    assert r1["lambda"] == pytest.approx(le * math.sqrt(12) / h)
    nu = Nd / (Ac * C25.fcd)
    M1 = max(20.0, Nd * (0.015 + 0.03 * h))
    assert r1["Md_tot"] == pytest.approx(M1 + Nd * le**2 / 10 * 0.005 / (h * (nu + 0.5)), rel=1e-9)
    M = r2["Md_tot"]                                             # satisfaz a equação implícita do método κ
    kappa = 32 * (1 + 5 * M / (h * Nd)) * nu
    assert M == pytest.approx(r2["alpha_b"] * M1 / (1 - r2["lambda"] ** 2 / (120 * kappa / nu)), rel=1e-9)
    assert 1.0 <= r1["Md_tot"] / r2["Md_tot"] < 1.25     # curvatura aproximada é mais conservadora aqui
    curto = segunda_ordem_direcao(Nd, 20.0, 20.0, 0.50, 3.0, Ac, C25)
    assert curto["Md_tot"] == pytest.approx(max(20.0, Nd * (0.015 + 0.03 * 0.5)))
    with pytest.raises(ValueError):
        segunda_ordem_direcao(Nd, 20.0, 20.0, 0.14, 4.5, Ac, C25)


def test_pilar_dimensionamento_atende_todas_as_situacoes():
    r = pilar_retangular(1100.0, 0.20, 0.50, 2.9, 2.9, C25, CA50, Mx_topo=40.0, Mx_base=-20.0, n_x=2, n_y=4)
    assert r["ok"]
    sec = RCSection.rectangular(0.20, 0.50, C25, CA50, 0.045, n_x=2, n_y=4, phi_mm=r["phi_mm"], n_fib=40)
    for N, Mx, My in r["casos"].values():
        assert sec.check(N, Mx, My)["eta"] <= 1.0 + 1e-6
    assert r["As_cm2"] >= 0.004 * 0.2 * 0.5 * 1e4


# ------------------------------------------------------------------ lajes e punção
def test_armadura_laje_e_minimos():
    r = armadura_laje(15.0, 0.12, 0.09, C25, CA50, "positiva_principal")
    rr = flexao_retangular(15.0, 1.0, 0.12, 0.09, C25, CA50)
    assert r["As_cm2_m"] == pytest.approx(max(rr["As_calc"], 0.0015 * 0.12) * 1e4, rel=1e-9)
    rmin = armadura_laje(0.5, 0.12, 0.09, C25, CA50, "positiva_bidirecional")
    assert rmin["As_cm2_m"] == pytest.approx(0.67 * 0.0015 * 0.12 * 1e4, rel=1e-6)


def test_puncao_pilar_interno_manual():
    c1 = c2 = 0.40
    d, F = 0.17, 600.0
    r = puncao_pilar_interno(F, c1, c2, d, 0.008, 0.008, C25)
    u1 = 1.6 + 4 * math.pi * d
    tau = F / (u1 * d) / 1e3
    tRd1 = 0.13 * (1 + math.sqrt(20 / 17)) * (100 * 0.008 * 25) ** (1 / 3)
    assert r["tau_Sd_C1_MPa"] == pytest.approx(tau) and r["tau_Rd1_MPa"] == pytest.approx(tRd1)
    assert coef_K(0.4, 0.4) == pytest.approx(0.60) and coef_K(0.6, 0.4) == pytest.approx(0.65)
    rm = puncao_pilar_interno(F, c1, c2, d, 0.008, 0.008, C25, Msd1=50.0)
    assert rm["tau_Sd_C1_MPa"] > r["tau_Sd_C1_MPa"]


# ------------------------------------------------------------------ combinações
def test_combinacoes():
    acts = [Action("G", "G"), Action("Q", "Q", "residencial"), Action("W", "Q", "vento")]
    elu = elu_normais(acts)
    assert elu["ELU Gdesf — principal Q"] == {"G": 1.4, "Q": 1.4, "W": pytest.approx(1.4 * 0.6)}
    assert elu["ELU Gfav — principal W"] == {"G": 1.0, "Q": pytest.approx(1.4 * 0.5), "W": 1.4}
    s = els(acts)
    assert s["ELS quase permanente"] == {"G": 1.0, "Q": 0.3, "W": 0.0}
    assert s["ELS frequente — principal Q"] == {"G": 1.0, "Q": 0.4, "W": 0.0}
