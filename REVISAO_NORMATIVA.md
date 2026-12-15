# Revisão normativa pendente — conferência pelo Verto

**Status:** PENDENTE · aberta em 2026-12-03 · responsável: Verto (engenheiro revisor)

Itens implementados com a formulação consagrada (em geral NBR 6118:2014 / NBR 8800:2008) por não ter sido
possível conferir o texto oficial da edição vigente. Estão marcados `CONFERIR` no código. Até a revisão,
resultados do motor são ESTUDO PRELIMINAR.

Para cada item: confirmar ("está certo") ou enviar trecho/valor correto → ajustar código, testes e skills.

## 1. NBR 6118:2023 + Emenda 1:2026 (concreto)
| # | Item | Implementado | Conferir | Código |
|---|---|---|---|---|
| 1.1 | Cortante — modelo I (17.4.2.2) | Vc = Vc0 = 0,6·fctd·bw·d; VRd2 = 0,27·αv2·fcd·bw·d; Asw/s = (Vsd−Vc)/(0,9·d·fywd), fywd ≤ 435 MPa; ρsw,mín = 0,2·fctm/fywk | Revisão do modelo I em 2023 | `design/beam.py::cortante_modelo1` |
| 1.2 | Flecha imediata (17.3.2.1.1) | Branson; Mr = α·fctm·Ic/yt (α = 1,5 ret.; 1,2 T); αf = Δξ/(1+50ρ') | Texto 2023 e ponderação de rigidez nos vãos (Em.1) | `design/beam.py::flecha` |
| 1.3 | Ponderação (tab. 11.1) e ψ (tab. 11.2) | γg = 1,4 (1,0 fav.), γq = 1,4, γεq = 1,2; ψ0/ψ1/ψ2: resid. 0,5/0,4/0,3; comerc. 0,7/0,6/0,4; bibl./garagem 0,8/0,7/0,6; vento 0,6/0,3/0; temp. 0,6/0,5/0,3 | Alteração da tabela 11.1 em 2023 | `design/combos.py` |
| 1.4 | Punção | Pilar interno: τRd2 = 0,27·αv·fcd (C); τRd1 = 0,13(1+√(20/d))(100ρfck)^(1/3) + 0,10σcp (C'); K tab. 19.2 | Limite superior de τRd1; **borda/canto (19.5.2.3, Em.1) não implementado — enviar fórmulas** | `design/slab.py` |
| 1.5 | Relação M–N–1/r (15.3.1), pilares 90 < λ ≤ 140 | Diagrama de cálculo 0,85·ηc·fcd (conservador) | Pico 1,10·fcd e γf3? | `design/advanced.py` |
| 1.6 | ρmín de lajes (tab. 19.1) | Negativa/positiva principal: ρmín; positiva bidirecional: 0,67ρmín; secundária: 0,5ρmín e ≥ 0,9 cm²/m | Valores 2023 | `design/slab.py::armadura_laje` |
| 1.7 | Torção (17.5) | Armadura mínima por ramo ρsw,mín·bw/2 | Critério de armadura mínima | `design/advanced.py::torcao_retangular` |
| 1.8 | Abertura de fissuras (tab. 13.4) | 0,4 / 0,3 / 0,3 / 0,2 mm (CAA I a IV) | Confirmar | `design/beam.py::fissuracao` |

## 2. NBR 8800:2024 (aço)
| # | Item | Implementado | Conferir | Código |
|---|---|---|---|---|
| 2.1 | Área efetiva / larguras efetivas (substitui Q) | **Não implementado** — seções esbeltas geram erro | Enviar expressões | `design/steel.py` |
| 2.2 | Mcr da FLT (novo cálculo 2024) | Mcr = Cb·π²EIy/Lb²·√[Cw/Iy·(1 + 0,039·J·Lb²/Cw)]; λp = 1,76√(E/fy); Mr = 0,7·fy·W | Expressão 2024 | `design/steel.py::flexao_x` |
| 2.3 | Demais valores de 2008 mantidos | FLM λp = 0,38√(E/fy); laminado λr = 0,83√(E/0,7fy), Mcr = 0,69EW/λ²; soldado λr = 0,95√(E/(0,7fy/kc)), Mcr = 0,90EkcW/λ²; FLA λp = 3,76√(E/fy), λr = 5,70√(E/fy); b/t: 0,56√(E/fy) (lam.), 0,64√(Ekc/fy) (sold.), alma 1,49√(E/fy); cortante kv = 5, 1,10/1,37/1,24; γa1 = 1,10, γa2 = 1,35; interação 5.5.1.2 | Confirmar se seguem iguais | `design/steel.py` |

## 3. NBR 7190-1:2022 (madeira)
| # | Item | Implementado | Conferir | Código |
|---|---|---|---|---|
| 3.1 | kmod | kmod1: 0,60 / 0,70 / 0,80 / 0,90 / 1,10; kmod2: 1,0 (classes 1–2), 0,8 (3–4) | Tabela 2022 | `design/timber.py` |
| 3.2 | βM (estabilidade lateral) | (1/0,26π)(βE/γf)(h/b)^1,5/(h/b − 0,63)^0,5, βE = 4, γf = 1,4 | Tabela 8 de 2022 | `design/timber.py::viga` |
| 3.3 | Padrões quando não informado | E0,05 = 0,7·E0,med; fm,k = fc0,k; ft0,k = fc0,k | Valores por classe | `design/timber.py::Timber` |
| 3.4 | Demais parâmetros | γw = 1,4 / 1,8; βc = 0,2 (serrada) / 0,1 (MLC); km = 0,7; λ ≤ 140 | Confirmar | `design/timber.py` |

## 4. SAP2000 / ETABS
| # | Item | Ação |
|---|---|---|
| 4.1 | Script OAPI nunca executado | Rodar `motor/examples/saida/portico_sap2000.py` (gerado por `examples/etapa5_integracao.py`) num Windows com SAP2000 e enviar `reacoes.csv` e `deslocamentos.csv` para auditoria |

## Já conferido e incorporado
ηc (8.2.10.1, 2023); parâmetros de concreto de alta resistência; As + As' ≤ 4 % Ac (17.3.5.2.4, Em.1:2026);
he da torção (17.5.1.4.1, Em.1:2026); χ da compressão inalterado na NBR 8800:2024.

## 5. Fundações — NBR 6122:2022 / NBR 6118:2023 (22.6, 22.7)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 5.1 | Acréscimo de tensão na borda da sapata | σmáx ≤ 1,3·σadm | `sapata_isolada` |
| 5.2 | Área mínima comprimida sob a sapata | ≥ 2/3 da base | `sapata_isolada` |
| 5.3 | Armadura mínima de sapata | 0,10 %·b·h | `sapata_isolada` |
| 5.4 | Limite da biela junto ao pilar (Blévot) | 1,4 / 1,75 / 2,1·Kr·fcd (2/3/4 estacas), Kr = 0,95 | `bloco_estacas` |
| 5.5 | Limite da biela junto à estaca | 0,85·Kr·fcd | `bloco_estacas` |
| 5.6 | Fator de segurança global (métodos semiempíricos) | FS = 2 | `capacidade_estaca` |
| 5.7 | Décourt-Quaresma: Qadm | mín(Qult/2; Rp/4 + Rl/1,3) | `capacidade_estaca` |
| 5.8 | Décourt (1996): α e β por tipo de estaca | tabela `DQ_AB` | `foundations.py` |
| 5.9 | Aoki-Velloso: K, α, F1, F2 | Cintra & Aoki (2010) | `AOKI_SOLO`, `AOKI_ESTACA` |

## 6. Vento (NBR 6123:2023, errata 2025) e estabilidade global (NBR 6118:2023, 15.5)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 6.1 | Tabela de S2: b, p e Fr por categoria/classe | valores da edição 1988 (`S2_PARAM`, `FR`) | `wind.py` |
| 6.2 | S3 por grupo | 1,10 / 1,00 / 0,95 / 0,88 / 0,83 | `wind.py` |
| 6.3 | S2 para z < 5 m | igual ao de z = 5 m | `fator_s2` |
| 6.4 | Rigidez para γz | vigas 0,4·Eci·Ic; pilares 0,8·Eci·Ic | `stability.py` |
| 6.5 | α1 para n ≥ 4 | 0,5 só pórticos; 0,6 associação; 0,7 só pilares-parede | `stability.py` |
| 6.6 | Majoração por 2ª ordem global | 0,95·γz para 1,1 < γz ≤ 1,3 | `stability.py` |
| 6.7 | Deslocamento lateral em serviço | ψ1·δk ≤ H/1700, ψ1 = 0,3 | `verto_app.vento` |

## 7. Escadas e reservatórios (NBR 6118:2023, NBR 6120:2019)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 7.1 | Sobrecarga de escadas | 2,5 kN/m² (entrada; com acesso ao público pode ser maior) | calculadora / `escada` |
| 7.2 | Armadura de distribuição de laje armada em uma direção | ≥ 20 % As, ≥ 0,9 cm²/m, s ≤ 33 cm | `stairs.py` |
| 7.3 | VRd1 de laje sem estribos | τRd·k·(1,2 + 40ρ1)·d, k = 1,6 − d ≥ 1 | `vrd1_laje` |
| 7.4 | Faixa de conforto 2e + p | 63–64 cm (Blondel; código de obras) | `escada` |
| 7.5 | Abertura de fissuras para estanqueidade | wk ≤ 0,2 mm (entrada) | `reservatorio` |
| 7.6 | Flexo-tração nas paredes | As = As,flexão + Nd/(2·fyd) por face | `tanks.py` |
| 7.7 | Sobrecarga na tampa | 1,0 kN/m² (entrada) | `reservatorio` |

## 8. Fundações parte 2 (NBR 6122:2022 / NBR 6118:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 8.1 | Alívio no pilar interno (viga alavanca) | 50 % de ΔN | `sapata_divisa` |
| 8.2 | Proporção b/a da sapata de divisa | 2 (entrada) | `sapata_divisa` |
| 8.3 | Altura das sapatas com viga (balanço transversal) | h ≥ c/2 e ≥ 40 cm (prática) | `foundations2.py` |
| 8.4 | Teixeira & Godoy (1996): E = α·K·N | α 3/5/7; K por solo (`TG_K`), solos compostos mapeados (`TG_MAPA`) | `foundations2.py` |
| 8.5 | Schmertmann (1978): Iz, C1, C2 | conforme publicação; sem nível d'água | `recalque_schmertmann` |
| 8.6 | Recalque admissível | 25 mm (entrada) | calculadora |
| 8.7 | Blocos 5+ estacas (CEB-70) | seção S1 a 0,15·ap; d ≤ 1,5·c1; mín. 0,10 %; cortante S2 não verificada | `bloco_ceb70` |
| 8.8 | Altura de bloco rígido | h ≥ (A − ap)/3, ≥ 1,2φ, ≥ 60 cm | `bloco_ceb70` |

## 9. Muro de arrimo de flexão (NBR 11682:2009 — em revisão; NBR 6118:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 9.1 | FS tombamento | ≥ 2,0 | `muro_flexao` |
| 9.2 | FS deslizamento | ≥ 1,5 | `muro_flexao` |
| 9.3 | Atrito base–solo | δ = 2/3·φ' (entrada) | `muro_flexao` |
| 9.4 | Empuxo passivo na frente | 50 % de ½·Kp·γ·h² (entrada; 0 se puder ser escavado) | `muro_flexao` |
| 9.5 | Tensões na base | σméd ≤ σadm; σmáx ≤ 1,3·σadm; resultante no núcleo central | `muro_flexao` |
| 9.6 | Coeficiente de majoração do empuxo | γf = 1,4 (NBR 8681) | `retaining.py` |

## 10. Bielas e tirantes: consolo, dente Gerber, viga-parede (NBR 6118:2023 seção 22; NBR 9062:2017)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 10.1 | Tensões limite em bielas e nós | fcd1 = 0,85·αv2·fcd; fcd2 = 0,60·αv2·fcd; fcd3 = 0,72·αv2·fcd | `limites_bielas` |
| 10.2 | Inclinação das bielas | 0,57 ≤ tan θ ≤ 2 | `consolo` |
| 10.3 | Força horizontal no consolo | Hd = 0,2·Fd quando não informada | `consolo` |
| 10.4 | Armadura de costura | ≥ 40 % do tirante, em 2/3 de d, s ≤ 10 cm e ≤ a | `consolo` |
| 10.5 | Suspensão do dente Gerber | Fd/fyd | `dente_gerber` |
| 10.6 | Definição de viga-parede biapoiada | l/h < 2 | `viga_parede` |
| 10.7 | Braço z e faixa do tirante | Leonhardt & Mönnig (CEB-FIP 1978) | `viga_parede` |
| 10.8 | Malha mínima de alma | 0,075 %·b por face e direção | `viga_parede` |

## 11. Edifício 3D — análise global (NBR 6118:2023; NBR 6123:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 11.1 | Excentricidade do vento (torção) | ±0,075·dimensão perpendicular | `edificio` |
| 11.2 | Desaprumo global | θ1 = 1/(100√H), 1/300 ≤ θ1 ≤ 1/200; θa = θ1·√((1 + 1/n)/2) | `edificio` |
| 11.3 | Vento × desaprumo | 30 % do vento > desaprumo → só vento; vento < 30 % do desaprumo → só desaprumo; senão os dois | `edificio` |
| 11.4 | Rigidez para γz | pilares 0,8·Eci·Ic; vigas 0,4·Eci·Ic | `edificio` |
| 11.5 | Deslocamentos em serviço | topo H/1700; entre pavimentos h/850 (ψ1 = 0,3 do vento) | `edificio` |
| 11.6 | Distribuição das cargas das lajes | áreas a 45°, como carga uniforme equivalente nas vigas | `_cargas_laje` |

## 12. Lajes nervuradas e protendidas (NBR 6118:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 12.1 | Mesa e nervura mínimas | hf ≥ máx(4 cm; livre/15); bw ≥ 5 cm | `laje_nervurada` |
| 12.2 | Critérios por espaçamento entre eixos | ≤ 65 cm laje; 65–110 cm mesa verificada e cortante como viga; > 110 cm grelha | `laje_nervurada` |
| 12.3 | Largura colaborante | bf = mín(s; bw + 0,2·L) | `laje_nervurada` |
| 12.4 | Tensão inicial na cordoalha (não aderente) | σpi = mín(0,80·fptk; 0,88·fpyk) | `faixa_protendida` |
| 12.5 | Perdas totais | 15 % (entrada) | `faixa_protendida` |
| 12.6 | Acréscimo de tensão no cabo não aderente | 70 + fck/(100ρp) ≤ 420 MPa (L/h ≤ 35); 70 + fck/(300ρp) ≤ 210 MPa | `faixa_protendida` |
| 12.7 | Coeficiente do hiperestático | γp = 1,2 desfavorável / 0,9 favorável | `faixa_protendida` |
| 12.8 | Tensões em serviço | tração ≤ fctk,inf (frequente); compressão ≤ 0,6·fck | `faixa_protendida` |
| 12.9 | Armadura passiva mínima | máx(ρmín − 0,5ρp; 0,5ρmín)·b·h | `faixa_protendida` |
| 12.10 | Flecha diferida da protendida | (1 + φ), φ = 2,0 | `faixa_protendida` |

## 13. Galpão em aço (NBR 8800:2024; NBR 6123:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 13.1 | Sobrecarga de cobertura | 0,25 kN/m² em projeção horizontal (Anexo B) | `galpao` |
| 13.2 | Coeficientes de ponderação | γg = 1,25 (1,0 favorável), γq = 1,5, γw = 1,4; ψ0: Q 0,5, W 0,6 | `galpao` |
| 13.3 | Imperfeições na análise de 2ª ordem | forças nocionais 0,3 % da gravidade; rigidez 0,8·E; K = 1 | `galpao` |
| 13.4 | Elementos esbeltos na compressão | área efetiva (AISC 360-16 E7: alma c1 0,18 c2 1,31; mesa c1 0,22 c2 1,49) | `steel.compressao(area_efetiva=True)` |
| 13.5 | Pressão interna | cpi = +0,2 / −0,3 | `galpao` |
| 13.6 | Deslocamentos | viga L/250 (G + Q); topo da coluna H/300 (vento característico) — Anexo C | `galpao` |
| 13.7 | Coeficientes de pressão externa | entrada do engenheiro (tabelas 4 e 5) | calculadora |
| 11.7 | Espaçamento máximo das barras longitudinais de pilar | ≤ 40 cm entre eixos (18.4.2.2) | `building._arranjo_pilar` |
| 11.8 | Dimensionamento automático | lance de 2 pavimentos (o inferior governa); triagem de 2 combinações; vigas retangulares | `building._dimensionar` |

## 14. Detalhamento de vigas (NBR 6118:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 14.1 | Comprimento de ancoragem | lb = φ/4·fyd/fbd ≥ 25φ; lb,mín = máx(0,3lb; 10φ; 10 cm) | `detailing.ancoragem` |
| 14.2 | Situação de aderência | armadura superior em viga com h > 30 cm = má aderência (η2 = 0,7) | `detalhar_viga` |
| 14.3 | Gancho a 90° | pino 5φ (φ < 20) ou 8φ; ponta 8φ | `gancho` |
| 14.4 | α = 0,7 com gancho | só se cobrimento ≥ 3φ | `detalhar_viga` |
| 14.5 | Decalagem | modelo I; al do vão menos solicitado para a viga toda | `decalagem` |
| 14.6 | Corte das barras | máx(A + lb,nec; B + 10φ) | `_extensao` |
| 14.7 | Armadura até o apoio | ≥ 1/3 (ou 1/4) de As do vão e ≥ metade das barras | `detalhar_viga` |
| 14.8 | Traspasse | α0t pela tabela 9.4; l0t,mín = máx(0,3α0t·lb; 15φ; 20 cm) | `traspasse` |
| 14.9 | Armadura de pele | h > 60 cm: 0,10 % Ac,alma por face, s ≤ 20 cm | `detalhar_viga` |

## 15. Perfis formados a frio (NBR 14762:2010, confirmada em 2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 15.1 | Largura efetiva | λp = (b/t)/(0,95√(kE/σ)); limite 0,673 | `largura_efetiva` |
| 15.2 | Aba com enrijecedor de borda | expressões de Ia, n e k (base AISI) | `_aba_enrijecida` |
| 15.3 | Compressão global | χ = 0,658^λ0² (λ0 ≤ 1,5) ou 0,877/λ0²; γ = 1,20 | `compressao` |
| 15.4 | FLT | χ por trechos (0,6 e 1,336); γ = 1,10 | `flexao_x` |
| 15.5 | Cortante | kv = 5, três faixas de h/t | `cortante` |
| 15.6 | Momento no eixo fraco | Wy·(Aef/A)·fy/1,10 (aproximação conservadora, não é da norma) | `terca` |
| 15.7 | Combinações | 1,25G + 1,5Q e 1,0G + 1,4W | `terca`, `tesoura` |
| 15.8 | Flechas | terça L/180 (G+Q) e L/120 (sucção); tesoura L/250 | `terca`, `tesoura` |
| 15.9 | Flambagem distorcional | Ndist/Mdist por faixas finitas (mínimo distorcional da curva de assinatura), sem restrição das telhas; χdist = 1 (λ ≤ 0,561) ou (1 − 0,25/λ^1,2)/λ^1,2; γ = 1,20 / 1,10 | `fsm.py`, `distorcional` |
| 15.10 | Travamento à distorção | Lm < meia-onda distorcional não aumenta Ndist/Mdist (a favor da segurança) | `distorcional` |
| 15.11 | **NÃO VERIFICADO** | ligações da tesoura, seção líquida, web crippling | — |

## 16. Edifício com planta irregular

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 16.1 | Vento em planta recortada | fachada do retângulo envolvente | `edificio` |
| 16.2 | Lado de painel sem viga | carga redistribuída aos lados com viga | `edificio` |
| 16.3 | Pilar-parede | barra única; efeitos localizados (15.9) não verificados | `edificio` |

## 17. Detalhamento de pilares e sapatas; vigas do Edifício 3D (NBR 6118:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 17.1 | Estribos de pilar | φt ≥ máx(5 mm; φ/4); s ≤ mín(20 cm; menor dimensão; 12φ CA-50) | `detalhar_pilar` (18.4.3) |
| 17.2 | Proteção contra flambagem das barras | barras a mais de 20φt do canto pedem grampo (um grampo liga duas faces) | `detalhar_pilar` (18.2.4) |
| 17.3 | Traspasse de pilar | comprimido: l0c = lb (As,calc = As,ef) ≥ 15φ ≥ 20 cm; com tração: α0t·lb,nec (100 % na seção) | `detalhar_pilar` (9.5.2.2/9.5.2.3) |
| 17.4 | Malha da sapata | face a face com ganchos; 10 cm ≤ s ≤ 20 cm; ponta ≥ 8φ | `detalhar_sapata` (22.6.4.1.1) |
| 17.5 | Esperas do pilar | ancoradas na altura útil da sapata com pé horizontal; aviso se < 0,6·lb | `detalhar_sapata` |
| 17.6 | Vigas do edifício | envoltória ELU de todas as combinações e pavimentos do lance; engaste no extremo quando Md− > 5 % de Md+ | `_detalhar_vigas` |

## 18. Laje lisa protendida (NBR 6118:2023)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 18.1 | Faixa de pilar | 0,25·mín(ℓ1, ℓ2) para cada lado da linha de pilares (14.7.8) | `flatslab.py` |
| 18.2 | Hiperestático | M_B − P·e do pórtico inteiro, repartido entre as faixas pela largura | `flatslab.py` |
| 18.3 | Armadura negativa mínima sobre pilares | 0,00075·h·ℓ na faixa de pilar (19.3.3.2) | `flatslab.py` |
| 18.4 | Punção com protensão | Fsd,ef = 1,4(G + Q) − 0,9·ΣP·sen α no contorno C'; σcp médio em τRd1 | `flatslab.py` (19.5.2.6) |
| 18.5 | Demais critérios | os mesmos da faixa protendida (seção 13): σpi, perdas, Δσp, tensões, γp | `flatslab.py` |
| 18.6 | **NÃO VERIFICADO** | punção em pilares de borda e canto; momento desbalanceado laje–pilar; zonas de ancoragem | — |

## 19. Ligações metálicas e placas de base (NBR 8800:2008 — conferir revisão 2024)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 19.1 | Parafuso ao cisalhamento | 0,4 (rosca no plano) ou 0,5·Ab·fub/1,35 | `parafuso` (6.3.3.2) |
| 19.2 | Parafuso à tração | 0,75·Ab·fub/1,35; interação quadrática | `parafuso`, `interacao` (6.3.3.1/6.3.3.4) |
| 19.3 | Contato no furo | 1,2·lf·t·fu/1,35 ≤ 2,4·d·t·fu/1,35 | `contato` (6.3.3.3) |
| 19.4 | Solda de filete | 0,60·Aw·fw/1,35; metal-base 0,60·fy/1,10; pernas mínimas da tabela 10 | `solda_filete` (6.2.5) |
| 19.5 | Colapso por rasgamento | (0,6·fu·Anv + Cts·fu·Ant)/1,35 ≤ (0,6·fy·Agv + Cts·fu·Ant)/1,35 | `chapa_simples` (6.5.6) |
| 19.6 | Distâncias mínimas | 3d entre furos; ≈ 1,75d à borda (conferir tabela 14) | `chapa_simples` |
| 19.7 | Pressão no concreto | σc,Rd = fck/(γc·γn)·√(A2/A1) ≤ fck/γc, γn = 1,4 | `placa_base` |
| 19.8 | Placa de base | método do AISC Design Guide 1 (Y, T, balanço m/n/λn'); atrito μ = 0,4 | `placa_base` |
| 19.9 | **NÃO VERIFICADO** | ancoragem dos chumbadores no concreto (arrancamento, cone, fendilhamento) | — |

## 20. Consolo muito curto e viga-parede contínua

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 20.1 | Consolo muito curto (a/d < 0,5) | As,tir = 0,8·Fd/(fyd·μ) + Hd/fyd; costura ≥ 0,5·As,tir | `consolo_muito_curto` (NBR 9062:2017) |
| 20.2 | μ | 1,4 monolítico; 1,0 junta rugosa; 0,6 lisa | `MU_ATRITO` |
| 20.3 | τwu | 3,0 + 0,9·ρ·fyd ≤ 0,27·αv2·fcd ≤ 8 MPa | `consolo_muito_curto` |
| 20.4 | Viga-parede contínua | l/h < 3; z = 0,2(l + 1,5h) (1 ≤ l/h ≤ 3) ou 0,5l; momentos de viga contínua elástica | `viga_parede_continua` (22.4) |
| 20.5 | Armadura sobre apoio interno | distribuída de 0,2h a 0,8h | `viga_parede_continua` |
| 20.6 | Nó sobre apoio interno | CCC: σ ≤ fcd1; extremos CCT: σ ≤ fcd3 | `viga_parede_continua` |

## 21. Adensamento e radier (NBR 6122:2022)

| # | Item | Valor adotado | Onde |
|---|------|---------------|------|
| 21.1 | Acréscimo de tensão | Boussinesq, centro de retângulo flexível (Newmark) | `acrescimo_centro` |
| 21.2 | Adensamento | Terzaghi 1D; Cr até σ'p e Cc depois; subcamadas ≤ 0,5 m; alívio da escavação descontado | `recalque_adensamento` |
| 21.3 | Radier | placa sobre Winkler (k do geotécnico); pressão ≤ σadm e sem tração | `radier` |
| 21.4 | Distorção angular | ≤ 1/500 entre pilares (Bjerrum) | `radier` |
| 21.5 | Punção no radier | pilar interno, alívio da pressão do solo dentro de C' | `radier` |
