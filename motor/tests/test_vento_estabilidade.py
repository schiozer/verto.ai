"""Vento (NBR 6123) e estabilidade global (γz, α) — conferências independentes."""
import math

import pytest

from verto_struct import solve
from verto_struct.design.materials import Concrete
from verto_struct.design.stability import _deslocs, estabilidade_global, portico_plano
from verto_struct.design.wind import fator_s2, forcas_vento


@pytest.mark.parametrize("z,cat,cls,tab", [(10, 2, "B", 0.98), (10, 4, "B", 0.83), (30, 3, "A", 1.05),
                                           (20, 2, "B", 1.04), (5, 5, "A", 0.67)])
def test_s2_tabela_1988(z, cat, cls, tab):
    assert fator_s2(z, cat, cls) == pytest.approx(tab, abs=0.006)


def test_forca_pavimento_manual():
    r = forcas_vento(40.0, [3.0, 6.0, 9.0], 12.0, 1.2, 4, S1=1.0, grupo_s3=2)
    assert r["classe"] == "A"
    s2 = 0.86 * (9 / 10) ** 0.12
    q = 0.613 * (40 * s2) ** 2 / 1e3
    assert r["pavimentos"][-1]["F"] == pytest.approx(1.2 * q * 12 * 1.5)
    s2b = 0.86 * (5 / 10) ** 0.12                       # z = 3 m → tabela em z ≤ 5 m
    assert r["pavimentos"][0]["S2"] == pytest.approx(s2b)


def test_alpha_pilar_isolado_recupera_EI():
    c = Concrete(30)
    Hk = [10.0] * 6
    r = estabilidade_global(6, 3.0, [], (0.3, 0.6), (0.2, 0.5), c, 0.0, 0.0, Hk)
    assert r["EI_eq"] == pytest.approx(c.Ecs_MPa * 1e3 * 0.3 * 0.6**3 / 12, rel=1e-9)


def test_gamma_z_confere_com_p_delta():
    c = Concrete(30)
    n, h, vaos, pil, vig = 10, 3.0, [5.0, 5.0, 5.0], (0.25, 0.50), (0.20, 0.50)
    gk, qk, psi0 = 30.0, 8.0, 0.5
    Hk = [6.0] * n
    r = estabilidade_global(n, h, vaos, pil, vig, c, gk, qk, Hk, psi0=psi0)
    assert 1.05 < r["gamma_z"] < 1.3
    Eci = c.Eci_MPa * 1e3
    qd, Hd = 1.4 * (gk + psi0 * qk), [1.4 * x for x in Hk]
    m = portico_plano(n, h, vaos, pil, vig, 0.8 * Eci, 0.4 * Eci, qd, Hd)
    d1 = _deslocs(solve(m), n, 4)
    d2 = _deslocs(solve(m, second_order=True), n, 4)
    amp = sum(qd * 15 * b for b in d2) / sum(qd * 15 * a for a in d1)
    # γz estima a amplificação: M2/M1 = 1 + ΔM2/M1 ≈ γz
    M1 = r["M1"]
    assert (M1 + r["dM"] * amp) / M1 == pytest.approx(r["gamma_z"], rel=0.03)
