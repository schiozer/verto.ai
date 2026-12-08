"""Perfis formados a frio: propriedades contra fórmulas fechadas e comportamento das resistências."""
import math

import pytest

from verto_struct.design.coldformed import (PerfilFrio, area_efetiva, chi, compressao, flexao_x, largura_efetiva,
                                            terca, tesoura)


def test_propriedades_U_formulas_classicas():
    p = PerfilFrio(150, 50, 0, 2.0)
    t, h, b = 0.002, 0.148, 0.049
    assert p.A == pytest.approx(t * (h + 2 * b))
    assert p.Ix == pytest.approx(t * h**3 / 12 + 2 * b * t * (h / 2) ** 2)
    e = 3 * b**2 / (6 * b + h)                               # centro de torção a partir da alma
    assert abs(p.x0) == pytest.approx(e + p.xg)
    Cw = t * b**3 * h**2 / 12 * (3 * b + 2 * h) / (6 * b + h)
    assert p.Cw == pytest.approx(Cw, rel=1e-9)
    assert p.J == pytest.approx((h + 2 * b) * t**3 / 3)


def test_Ue_contra_tabela_NBR6355():
    # Ue 200×75×25×2,65 (NBR 6355): A ≈ 10,1 cm²; Ix ≈ 630 cm⁴; Iy ≈ 78 cm⁴ (cantos vivos: poucos % acima)
    p = PerfilFrio(200, 75, 25, 2.65)
    assert p.A * 1e4 == pytest.approx(10.1, rel=0.04)
    assert p.Ix * 1e8 == pytest.approx(630, rel=0.05)
    assert p.Iy * 1e8 == pytest.approx(78, rel=0.07)


def test_larguras_e_chi():
    assert largura_efetiva(0.02, 0.002, 4, 250e3) == 0.02
    assert largura_efetiva(0.2, 0.001, 4, 250e3) < 0.1
    assert chi(0) == 1 and chi(1.5) == pytest.approx(0.658**2.25) and chi(1.5000001) == pytest.approx(0.39, abs=0.001)
    p = PerfilFrio(200, 75, 25, 2.0)
    assert area_efetiva(p, 345e3) < area_efetiva(p, 100e3) <= p.A


def test_resistencias_monotonas():
    p = PerfilFrio(150, 60, 20, 2.0)
    N = [compressao(p, 250, L, L, L)["Nrd"] for L in (0.5, 1.5, 3.0)]
    M = [flexao_x(p, 250, L)["Mrd"] for L in (0.5, 2.0, 5.0)]
    assert N[0] > N[1] > N[2] > 0 and M[0] > M[1] > M[2] > 0
    assert M[0] <= p.Wx * 250e3 / 1.1 + 1e-9


def test_terca_e_tesoura_equilibrio():
    p = PerfilFrio(150, 60, 20, 2.0)
    r = terca(p, 345, 5.0, 1.8, 10, 0.1, 0.25, 0.6, 1)
    assert r["combos"][0]["Mx"] > 0 and r["flecha"] > 0 and any("distorcional" in a for a in r["avisos"])
    t = tesoura(12, 0.5, 15, 4, 5, 0.15, 0.25, 0.7, PerfilFrio(100, 50, 17, 2.65), PerfilFrio(75, 40, 15, 2.0), 250)
    th = math.atan(0.15)
    pp = t["peso"] * 9.81 / 1000
    total = 1.25 * (0.15 * 5 * 12 / math.cos(th) + pp) + 1.5 * 0.25 * 5 * 12
    assert 2 * t["reacoes"]["1,25G + 1,5Q"] == pytest.approx(total, rel=1e-6)
    # momento no meio do vão: banzos equilibram o momento isostático (ordem de grandeza)
    bi = max(b["N"] for b in t["barras"] if b["grupo"] == "banzo inferior")
    assert bi == pytest.approx(total * 12 / 8 / (0.5 + 0.15 * 6), rel=0.35)
