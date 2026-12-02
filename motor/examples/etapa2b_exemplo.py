"""Exemplo Etapa 2b: pórtico com rótula, cargas variadas, temperatura, P-Δ, flambagem e um pórtico 3D."""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from verto_struct import Model, Material, Section, solve, buckling, assert_all
from verto_struct.plot import save_all
from verto_struct.report import memorial, memorial3d
from verto_struct.frame3d import Model3D, Section3D, solve3d, assert_all3d

out = pathlib.Path(__file__).parent / "saida"
out.mkdir(exist_ok=True)
conc = Material("C30 (Ecs ≈ 27 GPa)", 27e6)

# ---------------- 2D: galpão com rótula na cumeeira -----------------
m = Model("Pórtico de galpão — rótula na cumeeira")
nos = {"A": (0, 0), "B": (0, 6), "K": (10, 8), "C": (20, 6), "D": (20, 0)}
for k, (x, y) in nos.items():
    m.node(k, x, y)
pil, vig = Section.rectangle(0.30, 0.60), Section.rectangle(0.25, 0.70)
n = 6   # pilares subdivididos (necessário para P-Δ/flambagem)
for lado, base, topo in (("E", "A", "B"), ("D", "D", "C")):
    prev = base
    for i in range(1, n):
        x0, y0 = nos[base]; x1, y1 = nos[topo]
        nid = f"{lado}{i}"
        m.node(nid, x0 + (x1 - x0) * i / n, y0 + (y1 - y0) * i / n)
        m.element(f"P{lado}{i}", prev, nid, conc, pil)
        prev = nid
    m.element(f"P{lado}{n}", prev, topo, conc, pil)
m.element("V1", "B", "K", conc, vig, release_j=True)
m.element("V2", "K", "C", conc, vig)
m.fixed("A"); m.fixed("D")
for v in ("V1", "V2"):
    m.load_element(v, qy=-12.0, system="global", case="G")
    m.load_element(v, qy=-5.0, system="global", case="Q")
m.load_point("V1", 4.0, Py=-30.0, system="global", case="G")         # talha / equipamento
m.load_element("PE3", qx=4.0, qx2=6.0, system="global", case="W")    # vento trapezoidal (ilustrativo)
m.load_element("PE4", qx=6.0, qx2=8.0, system="global", case="W")
m.load_temperature("V2", dT=15.0, case="T")

fat = {"G": 1.4, "Q": 1.4, "W": 0.84, "T": 0.72}   # fatores ilustrativos — o engenheiro define
r1 = solve(m, factors=fat)
r2 = solve(m, factors=fat, second_order=True)
assert_all(r1); assert_all(r2)
lam, modos, _ = buckling(m, factors=fat)
amp = abs(r2.displacement("B")[0] / r1.displacement("B")[0])
print(f"Deslocamento B: 1ª ordem {r1.displacement('B')[0]*1e3:.2f} mm | 2ª ordem {r2.displacement('B')[0]*1e3:.2f} mm "
      f"(amplificação {amp:.3f}) | λcr = {lam[0]:.2f} → 1/(1−1/λcr) = {1/(1-1/lam[0]):.3f}")
save_all(r2, str(out / "galpao"))
(out / "memorial_galpao.md").write_text(memorial(r2), encoding="utf-8")

# ---------------- 3D: pórtico espacial de 1 pavimento -----------------
m3 = Model3D("Pórtico espacial 6x5 m")
s3p, s3v = Section3D.rectangle(0.30, 0.30), Section3D.rectangle(0.20, 0.50)
pts = {"A": (0, 0), "B": (6, 0), "C": (6, 5), "D": (0, 5)}
for k, (x, y) in pts.items():
    m3.node(k, x, y, 0); m3.node(k + "t", x, y, 3.2)
    m3.element("P" + k, k, k + "t", conc, s3p); m3.fixed(k)
for eid, i, j in (("V1", "At", "Bt"), ("V2", "Bt", "Ct"), ("V3", "Ct", "Dt"), ("V4", "Dt", "At")):
    m3.element(eid, i, j, conc, s3v); m3.load_element(eid, qz=-20.0, system="global")
m3.load_node("Bt", Fx=15.0, Fy=10.0)
r3 = solve3d(m3)
assert_all3d(r3)
(out / "memorial_3d.md").write_text(memorial3d(r3), encoding="utf-8")
print("Memoriais e diagramas em", out)
