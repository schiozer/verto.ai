"""Planta irregular: equilíbrio global, redistribuição de cargas e validações de entrada."""
import pytest

from verto_struct.design.building import edificio
from verto_struct.design.materials import Concrete

c = Concrete(30)
BASE = dict(vaos_x=[5, 4, 6], vaos_y=[3, 5], n_pav=4, pe_direito=3, pilar=(0.25, 0.5), viga=(0.2, 0.5), t_laje=0.12, c=c)


def _equilibrio(r, q=2.0):
    for k in ("G", "WX", "WY"):
        assert r["controle"][k] == pytest.approx(0, abs=1e-6)
    assert sum(p["Nk_Q"] for p in r["pilares"]) == pytest.approx(r["n_pav"] * r["area"] * q, rel=1e-8)


def test_planta_em_L_secoes_e_pilar_parede():
    r = edificio(**BASE, sem_laje=[(2, 1)], secoes_pilar={(0, 0): (0.2, 1.5), (1, 1): (0.4, 0.4)}, dimensionar=True)
    _equilibrio(r)
    ids = {p["id"] for p in r["pilares"]}
    assert "P4.3" not in ids and len(ids) == 11 and r["area"] == pytest.approx(15 * 8 - 6 * 5)
    parede = next(p for p in r["pilares"] if p["id"] == "P1.1")
    assert (parede["bx"], parede["by"]) == (0.2, 1.5)
    assert {p["id"] for p in r["dim"]["pilares"]} == ids


def test_pilar_e_viga_suprimidos():
    r = edificio(**BASE, secoes_pilar={(1, 1): None}, sem_viga=[("X", 0, 0)])
    _equilibrio(r)
    assert len(r["pilares"]) == 11 and ["X", 0, 0] not in r["vigas_planta"]


def test_entradas_invalidas():
    with pytest.raises(ValueError, match="duas vigas"):
        edificio(**BASE, secoes_pilar={(0, 0): None}, sem_viga=[("X", 0, 0)])
    with pytest.raises(ValueError, match="fora da malha"):
        edificio(**BASE, sem_laje=[(5, 0)])
