"""Exemplo Etapa 5: salvar o modelo (JSON), exportar IFC4 (físico + analítico), gerar script OAPI para
SAP2000/ETABS e auditar resultados exportados de volta."""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from verto_struct import Material, Model, Section
from verto_struct.io import csi, ifc, json_model

out = pathlib.Path(__file__).parent / "saida"
out.mkdir(exist_ok=True)
c = Material("C30", 27e6)
m = Model("Pórtico P1 — integração")
for n, x, y in (("A", 0, 0), ("B", 0, 3.5), ("C", 7, 3.5), ("D", 7, 0)):
    m.node(n, x, y)
m.element("P1", "A", "B", c, Section.rectangle(0.25, 0.40))
m.element("V1", "B", "C", c, Section.rectangle(0.20, 0.60))
m.element("P2", "D", "C", c, Section.rectangle(0.25, 0.40))
m.fixed("A"); m.fixed("D")
m.load_element("V1", qy=-25, system="global", case="G")
m.load_element("V1", qy=-8, system="global", case="Q")
m.load_node("B", Fx=12, case="W")

json_model.save(m, str(out / "portico.json"))
print(ifc.export_ifc(m, str(out / "portico.ifc")))
print(csi.gerar_script_oapi(m, str(out / "portico_sap2000.py"), "SAP2000"))
# No Windows: python portico_sap2000.py → reacoes.csv / deslocamentos.csv. Aqui, simulamos com o próprio motor:
pr, pd = csi.exportar_resultados_csv(m, str(out))
aud = csi.auditar(m, pr, pd)
(out / "auditoria.md").write_text(aud["relatorio"], encoding="utf-8")
print("auditoria:", "OK" if aud["ok"] else "DIVERGÊNCIAS", f"({aud['n']} comparações)")
