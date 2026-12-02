# verto_struct — Engenharia Estrutural Computacional (Verto.AI)

Motor de análise estrutural em Python, construído com validação obrigatória.
Versão 0.6.0 — Etapas 1 a 5 (análise, MEF, dimensionamento e integração BIM/SAP2000/ETABS).

## Arquivos (pasta `motor/`)

| Arquivo | Conteúdo |
|---|---|
| `verto_struct/__init__.py` | API pública |
| `verto_struct/model.py` | Modelo 2D: nós, materiais, seções, barras (`frame`/`truss`), rótulas, apoios, molas, recalques e cargas por caso (nodal, distribuída trapezoidal/parcial, concentrada na barra, temperatura) |
| `verto_struct/solver.py` | Rigidez direta 2D com condensação de rótulas, casos e combinações, P-Δ (`second_order=True`), flambagem (`buckling`), esforços N/V/M e linha elástica exata |
| `verto_struct/frame3d.py` | Pórtico e treliça espaciais (6 GL/nó), eixos locais com `roll`, verificações 3D |
| `verto_struct/verification.py` | Simetria de K, resíduo, equilíbrio global e por barra, energia, compatibilidade (inclui rotações), rótulas, `compare()` |
| `verto_struct/analytical.py` | Soluções fechadas para benchmarking |
| `verto_struct/plot.py` | Diagramas N, V, M (lado tracionado) e deformada |
| `verto_struct/report.py` | Memorial de cálculo 2D (`memorial`) e 3D (`memorial3d`) com hash do modelo |
| `verto_struct/fem/mesh.py` | Malhas Q4 estruturadas/mapeadas, seleção de nós |
| `verto_struct/fem/plate.py` | Placa MITC4 (lajes, radiers): bordas, pilares, Winkler, cargas de área/linha/ponto, SPR, Wood-Armer, reações nas vigas |
| `verto_struct/fem/membrane.py` | Chapa em estado plano (Q4 modos incompatíveis — QM6) |
| `verto_struct/fem/shell_opensees.py` | Cascas via OpenSeesPy (ShellMITC4/ShellDKGQ) |
| `verto_struct/fem/convergence.py` | Estudo de malha: Richardson, ordem observada, GCI |
| `verto_struct/fem/analytical_plates.py` | Navier (Kirchhoff e Mindlin), placa engastada |
| `verto_struct/fem/plot.py`, `fem/report.py` | Mapas de esforços/flecha e memorial de laje |
| `verto_struct/design/materials.py` | Concreto (NBR 6118:2023, ηc, C20–C90) e aço; passos rastreáveis |
| `verto_struct/design/section.py` | Seção por fibras: flexão composta normal e oblíqua (ELU), área mínima |
| `verto_struct/design/beam.py` | Vigas: flexão (retangular/T, armadura dupla), cortante modelo I, fissuração, flecha |
| `verto_struct/design/column.py` | Pilares: λ, λ1, αb, M1d,mín, 2ª ordem local (curvatura e κ), dimensionamento oblíquo |
| `verto_struct/design/slab.py` | Lajes: armadura por metro (tabela 19.1), punção em pilar interno |
| `verto_struct/design/advanced.py` | Torção (17.5) e pilares 90 < λ ≤ 140 (M–N–1/r, fluência) |
| `verto_struct/design/steel.py` | Aço NBR 8800:2024 — perfis I não esbeltos: tração, compressão, flexão, cortante, interação |
| `verto_struct/design/timber.py` | Madeira NBR 7190-1:2022 — kmod, kc, flexão, cortante, flexo-compressão, estabilidade lateral |
| `verto_struct/io/json_model.py` | Formato JSON do modelo (2D/3D): salvar, abrir, versionar |
| `verto_struct/io/ifc.py` | IFC4: exporta físico + analítico; importa analítico ou eixos físicos |
| `verto_struct/io/csi.py` | SAP2000/ETABS: gera script OAPI (comtypes) e audita reações/deslocamentos exportados |
| `verto_struct/design/combos.py`, `design/report.py` | Combinações ELU/ELS (NBR 8681/6118) e memorial de dimensionamento |
| `tests/` | 119 testes — ver tabela de validação |
| `examples/portico_exemplo.py` | Pórtico com casos G/Q/W, combinação, diagramas e memorial |
| `examples/etapa2b_exemplo.py` | Galpão com rótula, cargas variadas, temperatura, P-Δ, flambagem + pórtico 3D |
| `examples/etapa3_laje_exemplo.py` | Laje com parede, convergência, mapas, Wood-Armer, reações nas vigas |
| `examples/etapa5_integracao.py` | JSON, IFC4, script SAP2000 e auditoria |
| `examples/etapa4_integrado.py` | Laje (MEF) → viga → pórtico → combinações → dimensionamento de viga, pilar e laje → memorial |

## Instalar numa sessão nova
1. `git clone https://github.com/schiozer/verto.ai` (o motor fica em `motor/`).
2. `pip install --break-system-packages -r motor/requirements.txt`
3. `cd verto.ai/motor && python3 -m pytest -q` → todos os testes têm de passar antes de usar.

## Uso mínimo
```python
from verto_struct import Model, Material, Section, solve, buckling, assert_all
from verto_struct.report import memorial
m = Model("Viga V1")
m.node("A", 0, 0); m.node("B", 6, 0)
m.element("V1", "A", "B", Material("C25", 25e6), Section.rectangle(0.2, 0.5))
m.pinned("A"); m.roller("B")
m.load_element("V1", qy=-12, case="G")                       # uniforme
m.load_element("V1", qy=0, qy2=-8, a=1, b=5, case="Q")      # trapezoidal parcial
m.load_point("V1", 2.5, Py=-30, case="G")                   # concentrada no vão
m.load_temperature("V1", dT=10, dTg=5, case="T")            # temperatura
r = solve(m, factors={"G": 1.4, "Q": 1.4, "T": 0.72})
assert_all(r)                                               # obrigatório
print(r.elements["V1"].extremes()["M"])
open("memorial.md", "w").write(memorial(r))
```
2ª ordem: `solve(m, factors=..., second_order=True)`. Flambagem: `lam, modos, _ = buckling(m, factors=...)`
(carga crítica = λ × carga aplicada). 3D: `from verto_struct.frame3d import Model3D, Section3D, solve3d, assert_all3d`.

## Convenções
- Unidades: kN, m, kN·m, kN/m² (E), kN/m (cargas distribuídas), °C.
- 2D global: X→, Y↑, Rz anti-horário. Local: x de i para j; y = x girado 90° anti-horário.
- N > 0 tração. M > 0 traciona a face −y local. O diagrama de M é sempre desenhado do lado tracionado;
  o sinal numérico de M num pilar depende do sentido i→j adotado.
- Temperatura: `dT` uniforme; `dTg` = T(face +y) − T(face −y), exige `Section.h`. α do `Material` (padrão 1e-5/°C).
- 3D: Z vertical; y local no plano vertical da barra apontando para cima (barra vertical: y = +X); z = x × y.
  `Iz` = flexão no plano x-y (eixo forte de viga com h em y), `Iy` = plano x-z, `J` = torção.
- `f_local` = forças que os nós aplicam na barra (sinal vetorial local).

## Validação (tests/)
| Grupo | Referência | Erro |
|---|---|---|
| Vigas (biapoiada, balanço, biengastada, engastada-apoiada, contínua, recalque, molas) | fórmulas clássicas | ≤ 1e-9 |
| Cargas concentradas, triangulares, parciais, momento no vão | fórmulas clássicas e modelo subdividido | ≤ 1e-9 |
| Rótulas: viga Gerber, pórtico triarticulado, barra biarticulada | estática | ≤ 1e-9 |
| Temperatura uniforme e gradiente | EAαΔT, EIαΔTg/h, αΔTgL²/8h | ≤ 1e-9 |
| Treliças plana (Pratt) e espacial (tripé) | método dos nós/seções | ≤ 1e-9 |
| Pórtico de Kleinlogel | fórmula fechada | ≤ 1e-5 (deformação axial) |
| P-Δ viga-coluna em balanço | solução exata (tan kL) | ≤ 2e-5 |
| Flambagem de Euler (K = 2 e K = 1) | π²EI/(KL)² | ≤ 1e-4 |
| 3D: flexão nos dois eixos, torção, grelha em L, roll | fórmulas clássicas | ≤ 1e-9 |
| 3D × 2D (pórtico plano) | motor 2D | ≤ 1e-9 |
| Pórtico 2D com rótula + cargas variadas; pórtico espacial | PyNite (independente) | ≤ 1e-6 |
| Placa apoiada (Mindlin/Kirchhoff), carga uniforme, pontual e linear | Navier | ≤ 0,1–0,5 % |
| Placa engastada: flecha, momento no centro e na borda | Taylor & Govindjee / Timoshenko | ≤ 0,5 % |
| Placa muito fina (a/h = 10⁴), malha distorcida, Winkler, laje lisa | Kirchhoff / exato / equilíbrio | ≤ 1 % |
| Placa MITC4 × OpenSeesPy ShellMITC4 | OpenSees | 1e-9 |
| Chapa: patch test (malha distorcida), flexão pura | exato | 1e-10 |
| Chapa: balanço com cortante | Timoshenko | ≤ 2 % |
| Casca de Scordelis-Lo | MacNeal & Harder (0,3024) | ≤ 1 % |
| Materiais NBR 6118 (fctm, Eci, Ecs, ηc, εc2, εcu, n, λ, αc) | expressões e tabela de ηc | exato |
| Flexão: KMD/KX/KZ; armadura dupla (ΣF, ΣM); T | equilíbrio / tabela clássica | ≤ 1e-9 |
| Bloco retangular × fibras parábola-retângulo (C25–C80, T) | modelo independente | ≤ 3–4 % |
| Fibras × integral analítica do diagrama parábola-retângulo | analítico | ≤ 0,2 % |
| Cortante modelo I, estádio II, fissuração, flecha (Branson, αf) | cálculo manual | exato |
| 2ª ordem local: curvatura (fórmula) e κ (equação implícita) | NBR 6118 15.8.3.3 | ≤ 1e-9 |
| Pilar: todas as situações de cálculo verificadas com a armadura adotada | fibras | η ≤ 1 |
| Punção pilar interno, K tabela 19.2; combinações ELU/ELS | cálculo manual | exato |
| Aço: Ney × autovalor de flambagem do motor; χ contínua; Mcr(λr) = Mr | modelo independente / consistência | ≤ 1e-4 / 5e-3 |
| Madeira: kc, resistências, flexo-compressão, viga | cálculo manual | exato |
| Torção; e_cc (fluência) | cálculo manual | exato |
| M–N–1/r: pico ≈ MRd do ELU; pilar-padrão acoplado satisfaz o ponto fixo | consistência | ≤ 3 % / 1e-6 |
| JSON e IFC4 ida e volta (2D com rótula e momento; 3D com roll): reações idênticas | modelo original | ≤ 1e-9 |
| IFC exportado × esquema IFC4 | ifcopenshell.validate | 0 erros |
| Auditoria CSI: concordância e detecção de divergência injetada (+10 %) | dados sintéticos | exato |

## Limitações atuais
- Euler-Bernoulli (sem deformação por cisalhamento); seções constantes por barra.
- P-Δ com rigidez geométrica consistente e normal constante por barra: subdividir barras comprimidas (≥ 4) para captar P-δ.
  `buckling` com barras rotuladas usa Kg condensado em λ = 1 (aproximação): para flambagem prefira barras sem rótula.
- 3D: só cargas nodais e uniformes em toda a barra; sem rótulas, temperatura e 2ª ordem no 3D.
- Não linearidade física (fissuração, plasticidade) fora do escopo — tratar pela norma do material.
- MEF: malhas de quadriláteros estruturadas/mapeadas (sem gerador automático para geometrias arbitrárias); placa e chapa lineares.

## Roadmap
- [x] Etapa 1 — Fundação: modelo, álgebra linear, testes, rastreabilidade.
- [x] Etapa 2a — Pórticos e treliças planas.
- [x] Etapa 2b — Rótulas, cargas na barra, temperatura, P-Δ, flambagem, pórtico e treliça 3D.
- [x] Etapa 3 — MEF: placas MITC4, chapas QM6, cascas (OpenSeesPy), convergência de malha.
- [x] Etapa 4a — Dimensionamento de concreto armado (NBR 6118:2023 + Em.1:2026) e memorial integrado.
- [x] Etapa 4b — Aço (NBR 8800:2024, I não esbelto), madeira (NBR 7190-1:2022), torção, pilares 90 < λ ≤ 140.
- [ ] Pendências normativas: área efetiva (aço esbelto), Mcr 2024, punção de borda/canto, ligações.
- [x] Etapa 5 — Integração: JSON, IFC4 (ida e volta), SAP2000/ETABS (script OAPI + auditoria). Script OAPI ainda não executado em Windows.
