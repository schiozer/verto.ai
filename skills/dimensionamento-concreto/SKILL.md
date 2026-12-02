---
name: dimensionamento-concreto
description: Dimensionamento e verificação de concreto armado pela ABNT NBR 6118:2023 + Emenda 1:2026 com o motor verto_struct (vigas, pilares com 2ª ordem local, lajes, punção, fissuração, flecha, combinações) e memorial rastreável.
---

# Dimensionamento de Concreto Armado (Skill 04)

Pré-requisito: motor instalado e testes passando (skill `engenharia-estrutural-computacional`).
Norma de referência: **ABNT NBR 6118:2023 + Emenda 1:2026** (equivale à "NBR 6118:2026"). Coeficientes
de combinação: NBR 8681 / NBR 6118 tabelas 11.1 e 11.2. Cargas: NBR 6120. Vento: NBR 6123.

## Regra de ouro
Dimensionar SOMENTE com esforços já validados (skills `analise-estrutural-matricial` / `elementos-finitos` +
`validacao-estrutural`). Todo resultado sai com `passos` (fórmula, valor, item da norma) → memorial.

## Fluxo
```python
import sys; sys.path.insert(0, "verto.ai/motor")
from verto_struct.design.materials import Concrete, Steel, choose_bars
from verto_struct.design.combos import Action, elu_normais, els
from verto_struct.design.beam import flexao_retangular, cortante_modelo1, estribos, fissuracao, flecha
from verto_struct.design.column import pilar_retangular
from verto_struct.design.slab import armadura_laje, puncao_pilar_interno
from verto_struct.design.section import RCSection, design_scale
from verto_struct.design import report as rep

conc, aco = Concrete(30, alpha_E=1.0), Steel()          # αE pelo agregado (8.2.8)
acoes = [Action("G", "G"), Action("Q", "Q", "residencial"), Action("W", "Q", "vento")]
elu, sls = elu_normais(acoes), els(acoes)                 # {nome: {caso: fator}} -> solve(m, factors=...)
res = {k: solve(m, factors=f) for k, f in elu.items()}    # uma análise por combinação (vale em 2ª ordem)
```
- **Viga:** `flexao_retangular(Md, bw, h, d, conc, aco, bf=, hf=)` (retangular/T, armadura dupla automática
  acima de x/d lim.), `cortante_modelo1(Vsd, bw, d, ...)` + `estribos(...)`, `fissuracao(M_freq, ...)`,
  `flecha(a_elastica_Ic, Ma_qp, ...)` (Branson + αf). A flecha elástica vem do motor com E = Ecs e Ic, combinação
  quase permanente.
- **Pilar:** `pilar_retangular(Nd, b, h, lex, ley, conc, aco, Mx_topo, Mx_base, My_topo, My_base, n_x, n_y,
  metodo="curvatura"|"kappa")` — esbeltez, λ1, αb, M1d,mín, 2ª ordem local (λ ≤ 90), verificação oblíqua por
  fibras em todas as situações de cálculo, As mín/máx, arranjo sugerido. Sinais de M: comprimem +y/+x; momentos
  de extremidades opostos (curvatura dupla) com sinais contrários.
- **Seção qualquer / verificação:** `RCSection(conc, aco, poligono, barras).check(Nd, Mx, My)` → η ≤ 1.
  `design_scale(...)` acha a área mínima mantendo o arranjo.
- **Laje:** momentos de Wood-Armer (skill `elementos-finitos`) × γf → `armadura_laje(md, h, d, ..., tipo)`
  (ρmín da tabela 19.1; tipo: negativa, positiva_bidirecional, positiva_principal, secundaria).
  Momento negativo de borda: usar `edge_distribution` (reações), não o campo extrapolado.
- **Punção:** `puncao_pilar_interno(Fsd, c1, c2, d, ρx, ρy, conc, Msd1, Msd2)` (contornos C e C').
- **Torção:** `advanced.torcao_retangular(TSd, VSd, bw, h, c1, conc, aco, VRd2)` — θ = 45°, he pela Em.1:2026,
  interação com cortante.
- **Pilares 90 < λ ≤ 140:** `advanced.pilar_padrao_mn1r(sec, Nd, M1d_A, αb, le, h, e_cc)` (curva M–N–1/r da
  seção por fibras) + `advanced.excentricidade_fluencia(Nsg, Msg, ea, le, Ic, conc, φ)` (15.8.4, obrigatória
  para λ > 90). CONFERIR em 15.3.1 o diagrama prescrito para a relação M–N–1/r; padrão = diagrama de cálculo
  (conservador).
- **Memorial:** `rep.memorial(titulo, [rep.secao(titulo, resultado, resumo), ...])`.
- Exemplo completo: `motor/examples/etapa4_integrado.py` (laje MEF → reação real na viga → pórtico →
  combinações → viga, pilar e laje → memorial).

## Pontos de atenção (CONFERIR com o texto oficial)
Redação revisada em 2023/2026 e ainda não conferida no texto oficial: cortante modelo I (17.4.2.2), flecha
imediata (17.3.2.1.1), tabela 11.1 (γf), punção em pilares de borda/canto (19.5.2.3 — não implementada).
Implementado e conferido: ηc (8.2.10.1), parâmetros de alta resistência, As+As' ≤ 4 % Ac (17.3.5.2.4, Em.1:2026),
x/d limite (14.6.4.3), he da torção (17.5.1.4.1, Em.1:2026). Fora do escopo atual: λ > 140 (método geral),
pilares-parede, protensão, consolos, blocos, ancoragem/detalhamento completo. Aço e madeira: skill
`dimensionamento-aco-madeira`.

## Julgamento de engenharia (sempre)
- Conferir ordem de grandeza: ρ de vigas 0,15 %–2 %; pilares 0,4 %–4 %; lajes ≥ ρmín.
- Cobrimento e CAA definidos com o contratante (tabela 7.2 / 13.4) — não presumir.
- Resultado é ESTUDO PRELIMINAR / PRÉ-DIMENSIONAMENTO até revisão e ART do engenheiro responsável.
