"""Laje nervurada (seção T, MEF equivalente) e faixa protendida (balanceamento e hiperestáticos)."""
import math

import numpy as np
import pytest

from verto_struct.design.beam import estadio2_retangular
from verto_struct.design.materials import Concrete, Steel
from verto_struct.design.slabs_special import estadio2_T, faixa_protendida, laje_nervurada, props_T

C30, C35, CA50 = Concrete(30), Concrete(35), Steel()


def test_props_T_retangulo():
    A, yc, Ic, yt = props_T(0.2, 0.1, 0.2, 0.5)
    assert A == pytest.approx(0.1) and yc == pytest.approx(0.25) and Ic == pytest.approx(0.2 * 0.5**3 / 12)


def test_estadio2_T_com_ln_na_mesa():
    bf, hf, bw, d, As = 0.6, 0.08, 0.12, 0.27, 2e-4
    x, I2 = estadio2_T(bf, hf, bw, d, As, CA50.Es / C30.Ecs)
    xr, I2r, _ = estadio2_retangular(bf, d, As, C30, CA50)
    assert x < hf and x == pytest.approx(xr) and I2 == pytest.approx(I2r)


def test_nervurada_unidirecional_biapoiada():
    s, L = 0.50, 6.0
    r = laje_nervurada(L, 1.0, "uni", s, 0.10, 0.25, 0.04, C30, CA50, bordas=("apoiada", "apoiada", "livre", "livre"),
                       g_rev=1.0, q=2.0, enchimento=0.3)
    w = r["pp"] + 1.0 + 2.0
    assert r["Md_pos"] == pytest.approx(1.4 * w * s * L**2 / 8)
    assert r["Vd"] == pytest.approx(1.4 * w * s * L / 2)


def test_nervurada_espessura_equivalente():
    r = laje_nervurada(6, 6, "bi", 0.6, 0.12, 0.30, 0.05, C30, CA50)
    _, _, Ic, _ = props_T(0.6, 0.05, 0.12, 0.30)
    assert 0.6 * r["h_eq"] ** 3 / 12 == pytest.approx(Ic)
    assert r["ok_geo"]
    ruim = laje_nervurada(6, 6, "bi", 1.0, 0.04, 0.30, 0.04, C30, CA50)
    assert not ruim["ok_geo"]


def test_protendida_vao_isolado_sem_hiperestatico():
    r = faixa_protendida([8.0], 0.20, C35, CA50)
    assert np.max(np.abs(r["Mhip"])) < 1e-6 * r["P"]
    i = int(np.argmin(np.abs(np.array(r["x"]) - 4.0)))
    assert r["MB"][i] == pytest.approx(-r["P"] * r["sag"][0], rel=1e-6)


def test_protendida_hiperestatico_linear_entre_apoios():
    r = faixa_protendida([7.0, 8.0, 7.0], 0.20, C35, CA50)
    x, Mh, ap = np.array(r["x"]), np.array(r["Mhip"]), r["xs_apoios"]
    for a, b in zip(ap[:-1], ap[1:]):
        sel = (x >= a - 1e-9) & (x <= b + 1e-9)
        p = np.polyfit(x[sel], Mh[sel], 1)
        assert np.max(np.abs(np.polyval(p, x[sel]) - Mh[sel])) < 1e-6 * r["P"]
    assert np.max(np.abs(Mh)) > 0.01 * r["P"]
