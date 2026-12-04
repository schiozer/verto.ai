---
name: elementos-especiais
description: Consolo curto, dente Gerber e viga-parede por bielas e tirantes (NBR 6118:2023, seção 22; NBR 9062:2017) com o motor verto_struct, com conferência por treliça e por elementos finitos de chapa.
---

# Elementos especiais por bielas e tirantes (verto_struct.design.special)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Funções
- `limites_bielas(Concrete)`: fcd1 = 0,85·αv2·fcd (CCC), fcd2 = 0,60·αv2·fcd (CTT), fcd3 = 0,72·αv2·fcd (CCT), αv2 = 1 − fck/250.
- `consolo(Fd, a, b, h, d, Concrete, Steel, Hd, c_apoio, larg_pilar)`: uma biela e um tirante; nó inferior CCC hidrostático define z (iterativo); T = (Fd·a + Hd·(z + h − d))/z; costura ≥ 40 % do tirante; verifica nó sob a placa e biela junto ao apoio (fcd3), 0,57 ≤ tan θ ≤ 2 e classificação por a/d.
- `dente_gerber(...)`: dente como consolo invertido + armadura de suspensão Fd/fyd junto ao canto reentrante.
- `viga_parede(p, l, h, b, Concrete, Steel, c_apoio, carga_inferior, mef)`: z e faixa do tirante por Leonhardt & Mönnig; tirante M/z; nó sobre o apoio e biela (fcd3); malha de alma; suspensão para carga na base; `mef=True` confere z por chapa QM6 (diferença < 8 % nos testes).

## Fluxo
1. Classificar: consolo curto 0,5 ≤ a/d ≤ 1 (muito curto exige atrito-cisalhamento — fora do escopo); viga-parede biapoiada l/h < 2.
2. Informar Hd conforme o apoio (NBR 9062); padrão 0,2·Fd.
3. Detalhar ancoragens dos tirantes (barra transversal soldada, laço) — não verificadas pelo motor.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 10)
Valores e numeração de fcd1/fcd2/fcd3 e do ângulo na NBR 6118:2023; Hd mínimo da NBR 9062; malha mínima de viga-parede; suspensão no dente.

## Fora do escopo
Consolo muito curto (atrito-cisalhamento), viga-parede contínua ou com aberturas, cargas concentradas em viga-parede, ancoragem.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
