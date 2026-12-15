# Calculadora estrutural do Verto

> Fonte da verdade: `docs/contexto/calculadora-estrutural.md` no GitHub (schiozer/verto.ai). O doc do Project é cópia — editar no git.

**Abrir:** https://schiozer.github.io/verto.ai/ (GitHub Pages, versão 0.18.0)

Página web para uso direto, sem instalar nada. Calcula no próprio navegador com o motor `verto_struct`
(pasta `app/` deste repositório).

## Abas
- **Viga contínua** — até 6 vãos; envoltória de M e V com sobrecarga alternada; armadura inferior por vão,
  superior nos apoios, estribos, abertura de fissuras e flecha; detalhamento e desenho de armação em DXF.
- **Pilar** — seção com barras, diagramas de interação, 2ª ordem local, arranjo e situação que governa;
  estribos, grampos, traspasse, quadro de ferros e desenho de armação em DXF.
- **Laje** — elementos finitos; bordas engastada/apoiada/livre; mapas de mx, my e flecha; armaduras
  sugeridas; carga em cada viga (kN/m).
- **Punção** — pilar interno.
- **Nervurada** — laje nervurada uni (vigotas/treliçada) ou bidirecional (cubetas): armadura por nervura (seção T),
  negativo e aviso de maciçamento, cortante, flecha e consumo de concreto.
- **Protendida** — faixa de laje contínua com cordoalha engraxada: traçado do cabo, número de cordoalhas,
  carga equilibrada, hiperestáticos, tensões em serviço, armadura passiva e flecha.
- **Laje lisa** — laje lisa protendida sem vigas (elementos finitos): cabos concentrados em X e distribuídos em Y,
  armadura passiva por faixa de pilar e central, punção nos pilares internos com a protensão, flecha.
- **Sapata** — sapata isolada rígida com N e momentos de serviço: dimensões, tensões no solo (sem tração),
  altura, armaduras (CEB-70) e compressão diagonal; malha, esperas do pilar, quadro de ferros e DXF.
- **Bloco** — 2, 3 ou 4 estacas (Blévot): altura, ângulo das bielas, tirante e armadura, tensões nas bielas;
  5 a 9 estacas (CEB-70): dimensões, armaduras nas duas direções e compressão diagonal; carga em cada estaca.
- **Divisa** — sapata de divisa com viga alavanca: sapata excêntrica, reação e alívio, sapata do pilar interno,
  armaduras e estribos da viga.
- **Associada** — sapata comum a dois pilares, centrada na resultante, com viga de rigidez.
- **Estaca** — capacidade de carga pela sondagem SPT (Aoki-Velloso e Décourt-Quaresma) e curva carga × comprimento.
- **Recalque** — recalque de sapata por Schmertmann com módulo do solo pelo SPT (Teixeira & Godoy).
- **Adensamento** — recalque de argila por adensamento (Terzaghi) e evolução no tempo.
- **Radier** — radier liso sobre base elástica: pressões no solo, recalques, armaduras nas duas faces e punção.
- **Edifício 3D** — análise global de prédio em malha regular ou planta irregular (lajes como diafragma, vento X e Y
  com torção, desaprumo, γz, deslocamentos, carga de cada pilar na fundação) e, opcionalmente, dimensionamento
  automático de todos os pilares (por lance de 2 pavimentos) e todas as vigas, com taxa de aço estimada e CSV para
  o Excel; detalhamento de todas as vigas contínuas e dos pilares num único DXF.
- **Vento e γz** — forças de vento por pavimento (NBR 6123:2023), pórtico de contraventamento, γz, α,
  deslocamento lateral em serviço e deformada.
- **Galpão em aço** — pórtico de alma cheia (colunas + vigas em duas águas): vento com cpe/cpi, análise de 2ª ordem,
  verificação NBR 8800 de colunas e vigas (utilização %), flecha, deslocamento lateral, reações na base e taxa de aço.
- **Terça e Tesoura** — perfis formados a frio (NBR 14762), com flambagem distorcional por faixas finitas.
- **Ligação** — ligação viga–pilar com chapa simples: parafusos, chapa, rasgamento e solda (NBR 8800).
- **Placa de base** — pressão no concreto, espessura da placa e chumbadores (N + M + V).
- **Muro de arrimo** — muro de flexão (L / T invertido): empuxo de Rankine, tombamento, deslizamento,
  tensões na base e armaduras do muro, do talão e da ponta, com a seção desenhada.
- **Consolo e dente** — consolo curto e dente Gerber por bielas e tirantes: tirante, costura, suspensão (dente),
  tensões na biela e sob o apoio, com o modelo desenhado; consolo muito curto (a/d < 0,5) por atrito-cisalhamento.
- **Viga-parede** — biapoiada ou contínua (2 a 4 vãos): tirantes, armadura sobre os apoios, malha de alma,
  tensões nos apoios; braço de alavanca conferido por elementos finitos.
- **Escada** — laje armada longitudinalmente com patamares: armadura principal e de distribuição, cortante,
  fissuras, flecha com fluência e carga nas vigas de apoio.
- **Reservatório** — caixa retangular: paredes, fundo e tampa por elementos finitos, armadura por face com
  tração direta e verificação de fissuras para estanqueidade.

## Como usar
1. Abrir o link e esperar "Motor pronto ✓" no topo (1ª vez: 10–30 s; laje, nervurada bidirecional, laje lisa,
   radier, reservatório ou viga-parede baixam mais ~30 MB na primeira vez).
2. Preencher obra e engenheiro (ficam salvos), escolher a aba, ajustar os dados e tocar em **Calcular**.
3. Ver o resultado e o memorial passo a passo; **Baixar memorial** (abre no Word/navegador) ou **Copiar**;
   onde houver, **Baixar desenho de armação (DXF)**.

Valores com vírgula decimal (ex.: 4,5). Dimensões de seção em cm; vãos em m; cargas em kN/m ou kN/m²;
perfis de aço e ligações em mm; tensão do solo em kPa (100 kPa ≈ 1 kgf/cm²). Sondagem: uma linha por metro,
"N_SPT tipo de solo". Vento: V0 do mapa de isopletas, Ca (arrasto) e cpe (galpão) das tabelas da NBR 6123 são
informados pelo engenheiro. Consolo, dente, viga-parede, ligação e placa de base: cargas já majoradas (de cálculo).

## Histórico
- 0.18.0: distorcional por faixas finitas; DXF de pilar, sapata e edifício; abas Laje lisa, Adensamento, Radier,
  Ligação e Placa de base; consolo muito curto e viga-parede contínua. Corrigidas as unidades de 5 abas antigas
  (consolo: a; viga-parede: h; reservatório: b; muro: hs; galpão: cpe) — refazer cálculos anteriores nessas abas.
- 0.17.0: detalhamento e DXF na aba Viga; Edifício 3D com planta irregular; Terça e Tesoura.

## Importante
- Resultados são **estudo preliminar / pré-dimensionamento**; não substituem projeto com ART.
- Itens normativos aguardando conferência: `REVISAO_NORMATIVA.md` (seções 1 a 21).
- Atualização: depois de mudar o motor, rodar `python3 app/src/build_bundle.py` e `python3 app/src/test_bundle.py`
  (roda todas as abas só com o pacote, como no navegador) e publicar `app/site/` no branch `gh-pages`.
