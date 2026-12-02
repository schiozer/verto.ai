---
name: analise-estrutural-matricial
description: Análise de vigas, pórticos e treliças planas pelo método da rigidez direta com o motor verto_struct (repo schiozer/verto.ai): esforços, reações, deslocamentos, diagramas e memorial.
---

# Análise Estrutural Matricial (Skill 02)

Pré-requisito: motor instalado e testes passando (ver skill `engenharia-estrutural-computacional`).

## Modelagem 2D
```python
import sys; sys.path.insert(0, "verto.ai/motor")
from verto_struct import Model, Material, Section, solve, solve_cases, combine, buckling, assert_all
from verto_struct.report import memorial
from verto_struct.plot import save_all

m = Model("Pórtico P1")
conc = Material("C30", 27e6)                  # E em kN/m²; alpha=1e-5/°C padrão
m.node("A", 0, 0); m.node("B", 0, 3.5); m.node("C", 7, 3.5); m.node("D", 7, 0)
m.element("P1", "A", "B", conc, Section.rectangle(0.25, 0.40))
m.element("V1", "B", "C", conc, Section.rectangle(0.20, 0.60), release_j=True)   # rótula em C
m.element("P2", "D", "C", conc, Section.rectangle(0.25, 0.40))
m.fixed("A"); m.fixed("D")                    # também: pinned, roller(n,'y'), support(n, ux, uy, rz, kx, ky, kr, dx, dy, drz)
m.load_element("V1", qy=-25, system="global", case="G")                     # uniforme
m.load_element("V1", qy=-4, qy2=-12, a=1.0, b=5.0, system="global", case="Q")  # trapezoidal parcial
m.load_point("V1", 3.0, Py=-40, system="global", case="G")                  # concentrada no vão (Mz também)
m.load_node("B", Fx=12, case="W")
m.load_temperature("V1", dT=15, dTg=5, case="T")   # dTg = T(+y) − T(−y), exige Section.h
casos = solve_cases(m)
elu = combine(casos, {"G": 1.4, "Q": 1.4, "W": 0.84}, "ELU-1")   # fatores definidos pelo engenheiro
assert_all(elu)
```

## 2ª ordem e estabilidade
- `solve(m, factors=..., second_order=True)` — P-Δ com rigidez geométrica consistente, iterativo.
  Superposição não vale: resolva cada combinação diretamente (combine() recusa resultados de 2ª ordem).
- `lam, modos, lin = buckling(m, factors=...)` — λcr; carga crítica = λcr × carga aplicada.
- Subdividir barras comprimidas (≥ 4 por pilar) para captar P-δ e o modo de flambagem.
- Conferência rápida: amplificação de deslocamentos P-Δ ≈ 1/(1 − 1/λcr).
- `StabilityError` = carga acima da crítica ou K + Kg não positiva definida.
- Isso é 2ª ordem geométrica elástica: γz, rigidez reduzida (0,4·EcI, 0,8·EcI…) e imperfeições
  da ABNT NBR 6118 são decisões do engenheiro — reduzir E·I na Section/Material e declarar.

## Pórtico/treliça 3D
```python
from verto_struct.frame3d import Model3D, Section3D, solve3d, assert_all3d
from verto_struct.report import memorial3d
m3 = Model3D("Pórtico espacial")      # Z vertical
m3.node("A", 0, 0, 0); m3.node("At", 0, 0, 3.2)
m3.element("P", "A", "At", conc, Section3D.rectangle(0.3, 0.3))   # roll=graus para girar a seção
m3.fixed("A")                                    # support(n, ux, uy, uz, rx, ry, rz)
m3.load_node("At", Fx=10, Fz=-50)
m3.load_element("P", qx=2, system="global")      # uniforme em toda a barra
r3 = solve3d(m3); assert_all3d(r3)
```
Eixos locais: y no plano vertical da barra, para cima (barra vertical: y = +X); z = x × y.
`Iz` flexão no plano x-y, `Iy` no plano x-z. Esforços: `N, Vy, Vz, T, My, Mz` (x).
3D ainda sem rótulas, cargas concentradas no vão, temperatura e 2ª ordem → criar nós / usar OpenSeesPy.

## Resultados
- `res.elements[id].N(x)`, `.V(x)`, `.M(x)`, `.v(x)` (flecha local), `.theta(x)`, `.extremes()`.
- `res.displacement(nó)`, `res.reaction(nó)` (inclui molas).
- Linha elástica obtida por integração exata de M/EI — vale com rótulas, cargas variadas e temperatura.
- Mecanismos geram `MechanismError` com os GL envolvidos — corrigir vínculos, nunca "forçar" com molas fictícias sem declarar.
- Nó só com treliças/rótulas tem rotação restringida automaticamente (fica registrado nas notas);
  momento aplicado num nó assim é erro.
- `combine` não aceita modelos com recalque; usar `solve(m, factors=...)`.

## Boas práticas de modelo
- Seção coerente com o sentido de flexão (h na direção do y local).
- Para cargas em barra não é preciso subdividir (solução exata); subdividir só para 2ª ordem/flambagem.
- Pórticos esbeltos: rodar `buckling` e P-Δ; reportar λcr e a amplificação.

## Entrega
1. `assert_all(res)` sem falhas.
2. Benchmark (skill `validacao-estrutural`).
3. `memorial(res, benchmarks=[...])` + `save_all(res, prefixo)` (3D: `memorial3d`).
4. Resumo: reações, esforços máximos por barra, deslocamentos máximos vs limites de serviço aplicáveis.
