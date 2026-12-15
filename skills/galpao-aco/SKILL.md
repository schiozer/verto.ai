---
name: galpao-aco
description: Galpão em aço com pórtico de alma cheia (colunas e vigas em duas águas) pelo motor verto_struct: vento NBR 6123, análise de 2ª ordem com imperfeições, verificação NBR 8800:2024 (inclusive alma esbelta por área efetiva), deslocamentos e reações na base.
---

# Galpão em aço (verto_struct.design.shed)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Função
`galpao(L, H, inclinacao_%, espac, col: ISection, vig: ISection, aco, base, g_cob, q_cob, g_fech, V0, S1, categoria, grupo_s3, comprimento, cpe90, cpe0, cpi, Ly_col, Lb_viga)`
- Pórtico plano (colunas + vigas inclinadas), bases rotuladas ou engastadas.
- Cargas: G (cobertura, fechamento, peso próprio), Q (sobrecarga de cobertura em projeção), vento 90° e 0° com cpi +0,2 e −0,3. cpe são ENTRADAS (tabelas 4 e 5 da NBR 6123).
- Combinações: 1,25G + 1,5Q; vento principal; sobrecarga principal com 0,6W; 1,0G + 1,4W (arrancamento).
- Análise de 2ª ordem (P-Δ) por combinação com forças nocionais 0,3 % e rigidez 0,8·E (NBR 8800 4.9.7); K = 1 no plano.
- Verificação: compressão (área efetiva para alma/mesa esbelta — AISC 360-16 E7, CONFERIR NBR 8800:2024), tração, flexão (FLT, FLM, FLA), cortante, interação.
- Serviço: flecha da viga L/250 (G + Q), topo da coluna H/300 (vento). Reações de cálculo na base (compressão, arrancamento, horizontal) e taxa de aço.

## Fluxo
1. Ler cpe nas tabelas da NBR 6123 para as proporções do galpão.
2. Ajustar perfis até utilização ≤ 100 % e deslocamentos no limite (muitas vezes o deslocamento lateral governa).
3. Testes: equilíbrio gravidade + nocionais e resultantes do vento conferidas à mão.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 13)
Sobrecarga de cobertura, γ e ψ das combinações, forças nocionais e rigidez reduzida, área efetiva, limites de deslocamento, cpi.

## Fora do escopo
Ancoragem dos chumbadores no concreto, ligações rígidas (terças, tesouras, chapa simples e placa de base estão em `coldformed` e `connections`), contraventamentos, pontes rolantes, mísulas e seção variável, tesouras treliçadas.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
