"""Etapa 5 — integração: JSON, IFC4 (ida e volta, validação de esquema) e SAP2000/ETABS (script OAPI + auditoria)."""
import csv
import os

import numpy as np
import pytest

from verto_struct import Material, Model, Section, solve
from verto_struct.frame3d import Model3D, Section3D, solve3d
from verto_struct.io import csi, json_model

C30 = Material("C30", 27e6)


def portico():
    m = Model("pórtico IO")
    for n, x, y in (("A", 0, 0), ("B", 0, 3), ("C", 6, 3), ("D", 6, 0)):
        m.node(n, x, y)
    m.element("P1", "A", "B", C30, Section.rectangle(0.2, 0.4))
    m.element("V1", "B", "C", C30, Section.rectangle(0.2, 0.5), release_j=True)
    m.element("P2", "D", "C", C30, Section.rectangle(0.2, 0.4))
    m.fixed("A"); m.pinned("D")
    m.support("D", True, True, False, kr=0.0)
    m.load_element("V1", qy=-20, system="global", case="G")
    m.load_node("B", Fx=10, Mz=5, case="W")
    return m


def espacial():
    m = Model3D("espacial IO")
    s = Section3D.rectangle(0.25, 0.40)
    for n, (x, y) in {"A": (0, 0), "B": (5, 0), "C": (5, 4)}.items():
        m.node(n, x, y, 0); m.node(n + "t", x, y, 3)
        m.element("P" + n, n, n + "t", C30, s); m.fixed(n)
    m.element("V1", "At", "Bt", C30, s); m.element("V2", "Bt", "Ct", C30, s, roll=90)
    m.load_element("V1", qz=-12, system="global", case="G")
    m.load_node("Ct", Fx=8, Fy=-3, case="W")
    return m


def _reacs(m, res):
    return np.array([res.reaction(n) for n, nd in m.nodes.items() if any(nd.restraints)])


def test_json_ida_e_volta_2d_e_3d(tmp_path):
    for m, sv in ((portico(), solve), (espacial(), solve3d)):
        p = tmp_path / "m.json"
        json_model.save(m, str(p))
        m2 = json_model.load(str(p))
        np.testing.assert_allclose(_reacs(m2, sv(m2)), _reacs(m, sv(m)), rtol=1e-12, atol=1e-12)


def test_ifc_analitico_ida_e_volta_2d(tmp_path):
    pytest.importorskip("ifcopenshell")
    from verto_struct.io import ifc
    m = portico()
    p = str(tmp_path / "p.ifc")
    out = ifc.export_ifc(m, p)
    assert out["avisos"] == []
    m2, av = ifc.import_ifc(p)
    assert isinstance(m2, Model) and m2.elements["V1"].release_j
    assert sorted(m2.cases) == sorted(m.cases)
    np.testing.assert_allclose(_reacs(m2, solve(m2)), _reacs(m, solve(m)), rtol=1e-9, atol=1e-9)


def test_ifc_valido_pelo_esquema(tmp_path):
    pytest.importorskip("ifcopenshell")
    import ifcopenshell
    import ifcopenshell.validate
    from verto_struct.io import ifc
    p = str(tmp_path / "v.ifc")
    ifc.export_ifc(espacial(), p)
    log = ifcopenshell.validate.json_logger()
    ifcopenshell.validate.validate(ifcopenshell.open(p), log)
    assert log.statements == []
    f = ifcopenshell.open(p)
    assert len(f.by_type("IfcColumn")) == 3 and len(f.by_type("IfcBeam")) == 2
    assert len(f.by_type("IfcStructuralCurveMember")) == 5


def test_ifc_ida_e_volta_3d(tmp_path):
    pytest.importorskip("ifcopenshell")
    from verto_struct.io import ifc
    m = espacial()
    p = str(tmp_path / "e.ifc")
    ifc.export_ifc(m, p)
    m2, _ = ifc.import_ifc(p)
    assert isinstance(m2, Model3D)
    np.testing.assert_allclose(_reacs(m2, solve3d(m2)), _reacs(m, solve3d(m)), rtol=1e-9, atol=1e-9)


def test_ifc_fisico_importa_topologia(tmp_path):
    pytest.importorskip("ifcopenshell")
    from verto_struct.io import ifc
    m = portico()
    p = str(tmp_path / "f.ifc")
    ifc.export_ifc(m, p, analytical=False)
    m2, av = ifc.import_ifc(p)
    assert len(m2.nodes) == 4 and len(m2.elements) == 3
    assert m2.elements["V1"].section.A == pytest.approx(0.10)
    assert m2.elements["V1"].material.E == pytest.approx(27e6)
    assert any("apoios e cargas" in a for a in av)


def test_ifc_cargas_nao_exportaveis_geram_aviso(tmp_path):
    pytest.importorskip("ifcopenshell")
    from verto_struct.io import ifc
    m = portico()
    m.load_point("V1", 2.0, Py=-10, case="G")
    m.load_element("V1", qy=-5, qy2=-10, case="Q")
    out = ifc.export_ifc(m, str(tmp_path / "a.ifc"))
    assert len(out["avisos"]) == 2


def test_script_oapi_sap2000_e_etabs(tmp_path):
    for prog, m in (("SAP2000", portico()), ("ETABS", espacial())):
        p = tmp_path / f"modelo_{prog}.py"
        out = csi.gerar_script_oapi(m, str(p), prog)
        txt = p.read_text(encoding="utf-8")
        assert "PointObj.AddCartesian" in txt and "FrameObj.AddByPoint" in txt and "RunAnalysis" in txt
        assert ("CSI.SAP2000.API.SapObject" if prog == "SAP2000" else "CSI.ETABS.API.ETABSObject") in txt
        compile(txt, str(p), "exec")


def test_auditoria_concordante_e_divergente(tmp_path):
    m = portico()
    pr, pd = csi.exportar_resultados_csv(m, str(tmp_path))
    a = csi.auditar(m, pr, pd)
    assert a["ok"] and a["falhas"] == 0 and a["n"] > 20
    rows = list(csv.reader(open(pr)))
    for r in rows[2:]:
        if r[0] == "A" and r[1] == "G":
            r[4] = str(float(r[4]) * 1.10)                  # +10 % na reação vertical de A no caso G
    with open(pr, "w", newline="") as f:
        csv.writer(f).writerows(rows)
    b = csi.auditar(m, pr, pd)
    assert not b["ok"] and b["falhas"] == 1 and "DIVERGE" in b["relatorio"]
