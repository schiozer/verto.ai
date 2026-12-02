"""Exemplo: pórtico plano de concreto — casos G e Q, combinação ELU, diagramas e memorial."""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from verto_struct import Model, Material, Section, solve_cases, combine, assert_all
from verto_struct.plot import save_all
from verto_struct.report import memorial

out = pathlib.Path(__file__).parent / "saida"
out.mkdir(exist_ok=True)

conc = Material("C30 (Ecs ≈ 27 GPa)", 27e6)
pilar, viga = Section.rectangle(0.25, 0.40), Section.rectangle(0.20, 0.60)

m = Model("Pórtico P1 — exemplo")
m.node("A", 0, 0); m.node("B", 0, 3.5); m.node("C", 7.0, 3.5); m.node("D", 7.0, 0)
m.element("P1", "A", "B", conc, pilar)
m.element("V1", "B", "C", conc, viga)
m.element("P2", "D", "C", conc, pilar)
m.fixed("A"); m.fixed("D")
m.load_element("V1", qy=-25.0, system="global", case="G")   # permanente
m.load_element("V1", qy=-8.0, system="global", case="Q")    # variável
m.load_node("B", Fx=12.0, case="W")                          # vento (exemplo)

casos = solve_cases(m)
# Fatores ilustrativos: o engenheiro define a combinação conforme NBR 8681 / NBR 6118.
elu = combine(casos, {"G": 1.4, "Q": 1.4, "W": 1.4 * 0.6}, "ELU — Q principal, W secundária (ilustrativo)")
assert_all(elu)
save_all(elu, str(out / "portico"))
(out / "memorial_portico.md").write_text(memorial(elu), encoding="utf-8")
print((out / "memorial_portico.md").read_text(encoding="utf-8")[:1500])
