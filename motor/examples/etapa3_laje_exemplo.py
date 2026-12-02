"""Exemplo Etapa 3: laje de 6 × 4,5 m, h = 12 cm, três bordas apoiadas em vigas e uma engastada,
com carga de parede (faixa) — convergência de malha, mapas de momentos, Wood-Armer e reações nas vigas."""
import pathlib, sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

import numpy as np
from verto_struct.fem.mesh import rectangle
from verto_struct.fem.plate import PlateModel, assert_plate
from verto_struct.fem.convergence import mesh_study
from verto_struct.fem.plot import save_plate_maps
from verto_struct.fem.report import memorial_placa

out = pathlib.Path(__file__).parent / "saida"
out.mkdir(exist_ok=True)
a, b, h = 6.0, 4.5, 0.12
Ecs = 0.85 * 5600 * np.sqrt(30) * 1e3 * 1.0   # NBR 6118 8.2.8 (αE = 1, granito/gnaisse), C30 — conferir agregado


def modelo(n):
    p = PlateModel(rectangle(a, b, n, max(2, round(n * b / a))), Ecs, 0.2, h, "L1")
    p.rectangular_edges("engastada", "apoiada", "apoiada", "apoiada")
    p.pressure(25 * h + 1.0 + 1.5 + 2.0)          # PP + revestimento + forro + sobrecarga (ilustrativo, kN/m²)
    p.line_load(2.5 * 2.8, (3.5, 0.0), (3.5, b))   # parede de 2,8 m × 2,5 kN/m² apoiada na laje (kN/m)
    return p


st = mesh_study(lambda n: modelo(n).solve().at(a / 2, b / 2)["mx"], (8, 16, 32))
st_w = mesh_study(lambda n: modelo(n).solve().deflection.max(), (8, 16, 32))
p = modelo(32)
r = p.solve()
assert_plate(r)
save_plate_maps(r, str(out / "laje_L1"))
X, Y = p.mesh.nodes.T
vigas = {"V1 (y=0)": (np.isclose(Y, 0), (0, -1)), "V2 (x=6)": (np.isclose(X, a), (1, 0)),
         "V3 (y=4,5)": (np.isclose(Y, b), (0, 1)), "engaste (x=0)": (np.isclose(X, 0), (-1, 0))}
linhas = ["", "## Reações da laje nas vigas (carga nas vigas)", "| Borda | Reação média [kN/m] | máx [kN/m] | Total [kN] |",
          "|---|---|---|---|"]
for nome, (sel, nrm) in vigas.items():
    ed = r.edge_distribution(np.flatnonzero(sel), nrm)
    inner = ed["r"][1:-1]
    linhas.append(f"| {nome} | {inner.mean():.2f} | {inner.max():.2f} | {ed['R_total']:.2f} |")
ed = r.edge_distribution(np.flatnonzero(np.isclose(X, 0)), (-1, 0))
linhas.append(f"\nMomento negativo no engaste (meio do vão): {ed['m'][len(ed['m'])//2]:.2f} kN·m/m (pelas reações).")
txt = memorial_placa(r, st, "mx no centro (kN·m/m)", points={"centro": (a / 2, b / 2), "sob a parede": (3.5, b / 2)})
from verto_struct.fem.convergence import format_study
txt += "\n\n" + format_study(st_w, "flecha máxima (m)")
(out / "memorial_laje_L1.md").write_text(txt + "\n" + "\n".join(linhas), encoding="utf-8")
print(txt[-900:]); print("\n".join(linhas))
