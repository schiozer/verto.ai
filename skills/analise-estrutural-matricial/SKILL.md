---
name: analise-estrutural-matricial
description: Análise de vigas, pórticos e treliças planas pelo método da rigidez direta usando o motor verto_struct (repo schiozer/verto.ai). Use para esforços, reações, deslocamentos, diagramas N/V/M e memorial.
---

# Análise Estrutural Matricial (Skill 02)

Pré-requisito: motor instalado e testes passando (ver skill `engenharia-estrutural-computacional`).

## Modelagem
```python
import sys; sys.path.insert(0, "verto.ai/motor")
from verto_struct import Model, Material, Section, solve, solve_cases, combine, assert_all
from verto_struct.report import memorial
from verto_struct.plot import save_all

m = Model("Pórtico P1")
conc = Material("C30", 27e6)                  # E em kN/m²
m.node("A", 0, 0); m.node("B", 0, 3.5); m.node("C", 7, 3.5); m.node("D", 7, 0)
m.element("P1", "A", "B", conc, Section.rectangle(0.25, 0.40))
m.element("V1", "B", "C", conc, Section.rectangle(0.20, 0.60))
m.element("P2", "D", "C", conc, Section.rectangle(0.25, 0.40))
m.fixed("A"); m.pinned("D")                   # também: roller(n,'y'), support(n, ux, uy, rz, kx, ky, kr, dx, dy, drz)
m.load_element("V1", qy=-25, system="global", case="G")
m.load_element("V1", qy=-8,  system="global", case="Q")
m.load_node("B", Fx=12, case="W")
casos = solve_cases(m)
elu = combine(casos, {"G": 1.4, "Q": 1.4, "W": 0.84}, "ELU-1")   # fatores definidos pelo engenheiro
assert_all(elu)
```

## Recursos
- Elementos `frame` (Euler-Bernoulli) e `truss` (biarticulado; rotação de nó só-treliça é restringida automaticamente e anotada).
- Apoios rígidos, molas (kN/m, kN·m/rad) e recalques prescritos.
- Carga uniforme por barra em sistema `local` ou `global` (por metro de barra).
- Carga concentrada no vão: criar nó no ponto de aplicação.
- `res.elements[id].N(x)`, `.V(x)`, `.M(x)`, `.v(x)` (flecha local), `.extremes()`.
- `res.displacement(nó)`, `res.reaction(nó)` (inclui molas).
- Mecanismos geram `MechanismError` com os GL envolvidos — corrigir vínculos, nunca "forçar" com molas fictícias sem declarar.
- `combine` não aceita modelos com recalque (o recalque entraria em todos os casos); usar `solve(m, factors=...)`.

## Boas práticas de modelo
- Seção de pilar/viga coerente com o sentido de flexão (h na direção do y local).
- Vigas sobre apoios: para flechas exatas no vão basta 1 barra (solução exata para carga uniforme);
  dividir em mais barras só para cargas concentradas ou resultado em pontos intermediários.
- Rótula interna em pórtico ainda não é suportada nativamente → registrar como limitação ou usar OpenSeesPy.
- Para pórticos esbeltos, sinalizar necessidade de 2ª ordem (γz / P-Δ, ABNT NBR 6118).

## Entrega
1. `assert_all(res)` sem falhas.
2. Benchmark (skill `validacao-estrutural`).
3. `memorial(res, benchmarks=[...])` + `save_all(res, prefixo)`.
4. Resumo: reações, esforços máximos por barra, deslocamentos máximos vs limites de serviço aplicáveis.
