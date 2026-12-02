---
name: elementos-finitos
description: MEF para lajes/placas (MITC4), chapas em estado plano (QM6) e cascas (OpenSeesPy) com o motor verto_struct (repo schiozer/verto.ai), incluindo convergência de malha, Wood-Armer e reações nas vigas.
---

# Método dos Elementos Finitos (Skill 03)

Pré-requisito: motor instalado e testes passando (skill `engenharia-estrutural-computacional`).
`pip install --break-system-packages openseespy` para cascas.

## Qual elemento usar
| Problema | Ferramenta |
|---|---|
| Laje maciça, radier, laje lisa sobre pilares, sapata/radier em base elástica | `fem.plate.PlateModel` (MITC4 — placa fina ou espessa, sem travamento) |
| Viga-parede, consolo, parede, chapa com abertura, região D | `fem.membrane.MembraneModel` (Q4 + modos incompatíveis, estado plano de tensão/deformação) |
| Casca (cobertura curva, reservatório, laje inclinada, superfície 3D) | `fem.shell_opensees.solve_shell` (OpenSeesPy ShellMITC4/ShellDKGQ) |
| Barras (vigas, pórticos, treliças) | NÃO usar MEF de superfície: skill `analise-estrutural-matricial` |

## Laje (placa)
```python
import sys; sys.path.insert(0, "verto.ai/motor")
from verto_struct.fem.mesh import rectangle, quad_region
from verto_struct.fem.plate import PlateModel, assert_plate, wood_armer
from verto_struct.fem.convergence import mesh_study
from verto_struct.fem.plot import save_plate_maps
from verto_struct.fem.report import memorial_placa

def modelo(n):
    p = PlateModel(rectangle(6.0, 4.5, n, n), E=26e6, nu=0.2, h=0.12, name="L1")
    p.rectangular_edges("engastada", "apoiada", "apoiada", "apoiada")   # x=xmin, x=xmax, y=ymin, y=ymax
    p.pressure(6.5)                                  # kN/m², + para baixo
    p.line_load(7.0, (3.5, 0.0), (3.5, 4.5))         # parede, kN/m (independe da malha)
    p.point_load_anywhere(2.0, 1.0, 15.0)            # kN em qualquer ponto
    return p
st = mesh_study(lambda n: modelo(n).solve().at(3.0, 2.25)["mx"], (8, 16, 32))   # obrigatório
r = modelo(32).solve(); assert_plate(r)
nd = r.nodal()                       # mx, my, mxy, qx, qy, m1, m2 nos nós (SPR)
wa = wood_armer(nd["mx"], nd["my"], nd["mxy"])   # momentos de dimensionamento (armadura x-y)
ed = r.edge_distribution(nos_da_borda, normal_externa)   # reação na viga [kN/m] e momento de engaste
save_plate_maps(r, "saida/L1"); open("memorial.md", "w").write(memorial_placa(r, st, "mx centro"))
```
- Bordas: `apoiada` (w=0 e rotação tangencial nula — equivale a Kirchhoff), `apoiada_soft` (só w), `engastada`, `livre`.
  Borda qualquer: `p.edge(nós, tipo, 'x'|'y')`; nós por `mesh.where(lambda x, y: ...)`.
- Pilar: `p.column(x, y)` (rígido) ou `p.column(x, y, k)` (mola kN/m). Radier: `p.elastic_foundation(k_kN_m3)`.
- Formas não retangulares: `quad_region(cantos, nx, ny)`, ou montar `Mesh2D(nodes, elems)` (anti-horário).
- Convenção: flecha + para baixo; mx, my + tracionam a face inferior; momentos por metro.

### Regras de engenharia para lajes
- **Momento negativo em borda engastada / sobre viga contínua: usar `edge_distribution` (pelas reações), não o
  campo extrapolado** — o campo nodal subestima o pico na borda em malhas usuais.
- Sob pilar pontual o momento é singular: usar valor na face do pilar ou média numa faixa, nunca o pico nodal.
- Sob carga linear/pontual a convergência local é lenta (Mindlin): monitorar pontos fora da linha de carga.
- Flecha do MEF é imediata e elástica: fluência e fissuração (ABNT NBR 6118, 17.3.2) à parte.
- E da laje: Ecs da NBR 6118 (8.2.8), declarando agregado e classe; ν = 0,2 para concreto.
- Reações nas vigas (`edge_distribution`) alimentam o pórtico na skill `analise-estrutural-matricial`.

## Chapa (estado plano)
```python
from verto_struct.fem.membrane import MembraneModel, assert_membrane
mm = MembraneModel(rectangle(4.0, 2.0, 40, 20), E=26e6, nu=0.2, t=0.20, plane="stress")
mm.fix(mm.mesh.where(lambda x, y: (x < 0.21) & (y == 0)))          # apoios
mm.edge_load(mm.mesh.where(lambda x, y: y == 2.0), ty=-50.0)       # kN/m na borda
mm.body_force(by=-25.0)                                            # peso próprio kN/m³
r = mm.solve(); assert_membrane(r); nd = r.nodal()                  # sx, sy, txy, s1, s2, von_mises
```
Tensões em kN/m², tração +. Para viga-parede, extrair a resultante de tração na faixa inferior
(integrar sx·t na altura tracionada) para o tirante; conferir com bielas e tirantes (NBR 6118, 22).

## Casca (OpenSeesPy)
```python
from verto_struct.fem.shell_opensees import solve_shell, cylinder_patch
res = solve_shell(nodes_xyz, quads, E, nu, t, fixed={nó: (ux,uy,uz,rx,ry,rz)}, surface_load=(0, 0, -q))
# res["d"] (n,6), res["R"], res["stresses"][e] -> (4, 8): p11 p22 p12 m11 m22 m12 q1 q2 (eixos locais do elemento)
```
Antes de um modelo novo de casca, rodar o teste de Scordelis-Lo (`tests/test_fem.py`) — referência 0,3024.

## Convergência de malha (obrigatória para MEF)
`mesh_study(run, (8, 16, 32))` → valores, ordem observada p, Richardson, GCI. Aceitar só com variação < 2 % entre
as duas mais finas e GCI < 1 % (`st["aceito"]`). Se "REFINAR": refinar, ou mudar a grandeza monitorada
(sair de singularidades). Incluir a tabela (`convergence.format_study`) no memorial.

## Validação disponível (tests/test_fem.py)
Navier Kirchhoff e Mindlin (≤ 0,1 %), placa engastada (w, m centro e m borda ≤ 0,5 %), placa muito fina sem travamento,
carga pontual e linear, malha distorcida, Winkler, equilíbrio de laje lisa, patch test da chapa (exato),
flexão pura exata com malha grossa, balanço vs. Timoshenko, concordância placa × OpenSees (1e-9),
Scordelis-Lo (≤ 1 %).
