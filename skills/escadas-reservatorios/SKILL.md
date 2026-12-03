---
name: escadas-reservatorios
description: Escadas de concreto armado (laje armada longitudinalmente, com patamares) e reservatórios retangulares (paredes, fundo e tampa por MEF, flexo-tração e fissuração) com o motor verto_struct, NBR 6118:2023.
---

# Escadas e reservatórios (verto_struct.design.stairs / tanks)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Escada — `escada(espelho, piso, n_espelhos, h, Concrete, Steel, patamar_ini, patamar_fim, revestimento, q, uso)`
- Viga de 1 m em projeção horizontal, biapoiada, resolvida pelo motor. Lance: 25·(h/cos α + e/2) + rev. + q; patamar: 25·h + rev. + q.
- Saídas: Md, Vd × VRd1 (19.4.1), armadura principal e de distribuição (≥ 20 %, ≥ 0,9 cm²/m), wk (frequente), flecha com Branson e fluência (L/250), reações nas vigas, 2e + p (Blondel).
- Detalhe obrigatório no desenho: na quebra lance–patamar a barra inferior não segue o ângulo reentrante (empuxo ao vazio).

## Reservatório — `reservatorio(a, b, H_agua, H, hp, hf, ht, Concrete, Steel, com_tampa, q_tampa, wk_lim)`
- Paredes: placas MITC4 engastadas nos cantos e no fundo, topo apoiado na tampa (ou livre), pressão γw·(Hágua − y).
- Fundo engastado (γw·Hágua + peso próprio); tampa apoiada.
- Por face: Wood-Armer + tração direta da parede adjacente (Nd/2·fyd por face), armadura aumentada até wk ≤ wk_lim.
- Testes: parede em balanço (γH³/6) e engastada-apoiada (γH³/15) conferem com a teoria com erro abaixo de 2 %.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 7)
Sobrecarga de escada e de tampa (NBR 6120:2019); armadura de distribuição; limite wk para estanqueidade (a NBR 6118 não fixa); flexo-tração simplificada.

## Fora do escopo
Escadas em balanço, helicoidais, com viga lateral ou em "U" com patamar apoiado em três lados; reservatório elevado como viga-parede; reservatórios circulares; empuxo de solo em reservatório enterrado.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
