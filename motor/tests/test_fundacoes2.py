"""Fundações parte 2: viga alavanca, sapata associada, Schmertmann, bloco CEB-70."""
import math

import numpy as np
import pytest

from verto_struct.design.foundations2 import (arranjo_estacas, bloco_ceb70, modulo_spt, recalque_schmertmann,
                                              sapata_associada, sapata_divisa)
from verto_struct.design.materials import Concrete, Steel

C25, CA50 = Concrete(25), Steel()


def test_divisa_equilibrio_e_momento():
    N1, N2, l = 800.0, 1200.0, 4.5
    r = sapata_divisa(N1, N2, l, (0.20, 0.40), (0.30, 0.30), 250.0, C25, CA50)
    e, R1, a, xp1 = r["e"], r["R1"], r["a"], r["xp1"]
    assert R1 == pytest.approx(N1 * l / (l - e))
    assert abs(r["R_controle"]) < 1e-6
    assert r["dN"] == pytest.approx(R1 - N1)
    assert r["N2_red"] == pytest.approx(N2 - 0.5 * r["dN"])
    q = R1 / a
    x0 = N1 / q
    M0 = q * x0**2 / 2 - N1 * (x0 - xp1)
    Ma = q * a**2 / 2 - N1 * (a - xp1)
    assert r["viga"]["Mk"] == pytest.approx(max(abs(M0), abs(Ma)), rel=1e-3)
    assert R1 / (r["a"] * r["b"]) <= 250.0 / 1.05 * 1.0001 + 1e-9 or r["sigma"] <= 250.0


def test_associada_simetrica():
    N, l = 900.0, 3.0
    r = sapata_associada(N, N, l, (0.30, 0.30), (0.30, 0.30), 300.0, C25, CA50)
    assert r["x0"] + r["A"] / 2 == pytest.approx(l / 2)
    assert abs(r["controle_reacoes"]) < 1e-6
    q = 2 * N / r["A"]
    assert r["M_neg"] == pytest.approx(N * l / 2 - q * r["A"] ** 2 / 8, rel=1e-6)
    assert r["M_pos"] == pytest.approx(q * r["x0"] ** 2 / 2, rel=1e-6)
    assert r["sigma"] <= 300.0


def test_associada_assimetrica_centro_na_resultante():
    r = sapata_associada(600.0, 1400.0, 4.0, (0.25, 0.25), (0.40, 0.40), 250.0, C25, CA50)
    assert r["x0"] + r["A"] / 2 == pytest.approx(1400.0 * 4.0 / 2000.0)


def test_schmertmann_solo_uniforme_manual():
    B, q, Df, N = 2.0, 200.0, 1.0, 10
    spt, solos = [N] * 12, ["areia"] * 12
    r = recalque_schmertmann(B, B, q, Df, spt, solos, gamma_solo=18.0, t_anos=0.1, n_sub=400)
    dq = q - 18.0
    E = 3 * 0.9 * N * 1e3
    Izp = 0.5 + 0.1 * math.sqrt(dq / (18.0 + 18.0 * B / 2))
    area = (0.1 + Izp) / 2 * (B / 2) + Izp * (2 * B - B / 2) / 2
    C1 = 1 - 0.5 * 18.0 / dq
    assert r["rho_mm"] == pytest.approx(C1 * dq * area / E * 1e3, rel=1e-3)


def test_schmertmann_sondagem_curta():
    with pytest.raises(ValueError):
        recalque_schmertmann(2.0, 2.0, 200.0, 1.0, [10] * 4, ["areia"] * 4)


def test_modulo_spt_mapeado():
    E, exato = modulo_spt("argila silto-arenosa", 8)
    assert not exato and E == pytest.approx(7 * 0.20 * 8 * 1e3)


@pytest.mark.parametrize("n", [5, 6, 7, 8, 9])
def test_bloco_ceb70_equilibrio(n):
    r = bloco_ceb70(4000.0, n, 0.5, 0.5, 0.4, C25, CA50, Mxd=200.0, Myd=300.0)
    pos, Ni = r["posicoes"], r["N_estacas"]
    assert Ni.sum() == pytest.approx(4000.0)
    assert (Ni * pos[:, 0]).sum() == pytest.approx(300.0)
    assert (Ni * pos[:, 1]).sum() == pytest.approx(200.0)
    d = np.sqrt(((pos[:, None, :] - pos[None, :, :]) ** 2).sum(-1)) + np.eye(n) * 99
    assert d.min() >= r["e"] - 1e-9


def test_bloco_ceb70_momento_manual_6():
    Nd, ap, e = 3000.0, 0.5, 1.2
    r = bloco_ceb70(Nd, 6, ap, ap, 0.4, C25, CA50, e=e)
    x1 = ap / 2 - 0.15 * ap
    assert r["armadura"]["x"]["M1d"] == pytest.approx(2 * Nd / 6 * (e - x1))
