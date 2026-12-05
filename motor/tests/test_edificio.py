"""Edifício 3D: cargas das lajes, equilíbrio, rigidez lateral, orientação dos pilares, desaprumo e torção do vento."""
import math

import numpy as np
import pytest

from verto_struct.design.building import _cargas_laje, edificio
from verto_struct.design.materials import Concrete

C30 = Concrete(30)


@pytest.mark.parametrize("lx,ly", [(5.0, 4.0), (4.0, 6.0), (5.0, 5.0)])
def test_areas_45_graus_fecham(lx, ly):
    r = _cargas_laje(lx, ly, 10.0)
    assert 2 * r["x"] * lx + 2 * r["y"] * ly == pytest.approx(10.0 * lx * ly)


def test_equilibrio_global():
    r = edificio([5, 5], [4, 4], 4, 3.0, (0.25, 0.50), (0.20, 0.50), 0.12, C30, parede=5.0)
    assert abs(r["controle"]["G"]) < 1e-6 * r["P_G"]
    assert abs(r["controle"]["WX"]) < 1e-6 and abs(r["controle"]["WY"]) < 1e-6
    ids = {p["id"]: p for p in r["pilares"]}
    assert ids["P1.1"]["Nk_G"] == pytest.approx(ids["P3.3"]["Nk_G"], rel=1e-6)     # simetria


def test_rigidez_lateral_e_orientacao_do_pilar():
    """1 pavimento, 4 pilares, vigas muito rígidas: δ = F/(4·12EI/h³), com I do pilar na direção do vento."""
    h, bx, by = 3.0, 0.25, 0.60
    r = edificio([6.0], [6.0], 1, h, (bx, by), (0.40, 3.00), 0.12, C30, q=0.0, V0=40, excentricidade=0.0)
    E = C30.Ecs_MPa * 1e3
    for d_, I in (("X", by * bx**3 / 12), ("Y", bx * by**3 / 12)):
        F = r["Fx"][0] if d_ == "X" else r["Fy"][0]
        delta = F / (4 * 12 * E * I / h**3)
        assert r["perfil"][d_][1] / 0.3 == pytest.approx(delta, rel=0.06)


def test_desaprumo():
    n, h = 10, 3.0
    r = edificio([5, 5], [5], n, h, (0.3, 0.3), (0.2, 0.5), 0.12, C30)
    H = n * h
    th1 = min(max(1 / (100 * math.sqrt(H)), 1 / 300), 1 / 200)
    tha = th1 * math.sqrt((1 + 1 / 6) / 2)
    assert r["Fdes"][0] == pytest.approx(tha * (r["P_G"] + r["P_Q"]))


def test_gz_aumenta_com_pilares_esbeltos():
    a = edificio([5, 5, 5], [5, 5], 8, 3.0, (0.30, 0.60), (0.20, 0.55), 0.12, C30)
    b = edificio([5, 5, 5], [5, 5], 8, 3.0, (0.20, 0.40), (0.20, 0.55), 0.12, C30)
    assert b["gz"]["X"] > a["gz"]["X"] > 1.0


def test_limite_de_tamanho():
    with pytest.raises(ValueError):
        edificio([5] * 7, [5] * 7, 10, 3.0, (0.3, 0.3), (0.2, 0.5), 0.12, C30)


def test_dimensionamento_completo_coerente():
    r = edificio([5, 5, 5], [4.5, 4.5], 6, 3.0, (0.25, 0.60), (0.20, 0.55), 0.12, C30, g_rev=1.5, q=2.0, parede=6.0,
                 dimensionar=True)
    d = r["dim"]
    assert d["ok"] and d["taxa_kg_m2"] > 0
    nbx, nby = d["arranjo_pilar"]
    assert (0.60 - 2 * 0.045) / (nby - 1) <= 0.40 + 1e-9
    # Nd do 1º lance = maior reação de cálculo na base
    base = {p["id"]: p for p in r["pilares"]}
    for p in d["pilares"]:
        if p["lance"].startswith("1"):
            assert p["Nd"] == pytest.approx(base[p["id"]]["Nd_max"], rel=1e-6)
    # vigas do 1º pavimento: mesma envoltória da análise global
    env = {v["id"]: v for v in r["vigas_1"]}
    for v in d["vigas"]:
        if v["pav"] == 1:
            assert v["Md_neg"] == pytest.approx(-min(env[v["id"]]["Md_neg"], 0), rel=1e-9, abs=1e-9)
    assert len(d["vigas"]) == 6 * (3 * 3 + 4 * 2)          # (nx−1)·ny + nx·(ny−1) por pavimento
