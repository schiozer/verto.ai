# Verto.AI — Roadmap

> Fonte da verdade: `docs/contexto/roadmap.md` no GitHub (schiozer/verto.ai). O doc do Project é cópia — editar no git.

Atualizado em 15/12/2026. Motor `verto_struct` v0.18.0, 222 testes passando (10 pulados por dependências opcionais), calculadora com 27 abas de cálculo.

## Onde estamos

| Peça | Estado |
|------|--------|
| Motor (`motor/verto_struct`) | Análise matricial 2D/3D, P-Δ, flambagem, MEF (placa, chapa, casca), faixas finitas, dimensionamento NBR 6118 / 8800 / 7190 / 14762, fundações (inclusive adensamento e radier), vento, estabilidade, elementos especiais, edifício 3D (inclusive planta irregular), galpão, laje lisa protendida, ligações metálicas, detalhamento e DXF de vigas, pilares e sapatas |
| Calculadora web | **GitHub Pages**: https://schiozer.github.io/verto.ai/ — versão 0.18.0 publicada |
| Skills | 15 em `skills/` (propostas no claude.ai; salvar é decisão do Fabio) |
| Itens normativos a conferir | `REVISAO_NORMATIVA.md`, seções 1 a 21 (≈ 130 itens marcados CONFERIR) |

### Etapas concluídas
1. Python + análise matricial 2D (vigas, pórticos, treliças), validação
2. P-Δ, flambagem, pórtico 3D
3. MEF: lajes (MITC4), chapas (QM6), cascas (OpenSeesPy), convergência
4. Dimensionamento: concreto (viga, pilar, laje, punção, torção), aço, madeira, combinações
5. Integração: JSON, IFC4, SAP2000/ETABS (OAPI) com auditoria
6. Calculadora web para o Verto
7. Fundações: sapata, bloco (Blévot), estacas (Aoki-Velloso, Décourt-Quaresma)
8. Vento NBR 6123 + γz / α
9. Escadas e reservatórios
10. Fundações parte 2: divisa com viga alavanca, associada, recalque (Schmertmann), blocos 5–9 estacas (CEB-70)
11. Muro de arrimo de flexão
12. Consolo curto, dente Gerber, viga-parede (bielas e tirantes)
13. Edifício 3D — análise global (diafragma, vento com torção, desaprumo, γz, cargas na fundação)
14. Laje nervurada e faixa protendida (cordoalha engraxada)
15. Galpão em aço (pórtico de alma cheia, 2ª ordem com imperfeições, área efetiva)
16. Edifício 3D → dimensionamento automático de pilares e vigas
17. Detalhamento de vigas (ancoragem, decalagem, quadro de ferros) e desenho DXF
18. Terças e tesouras em perfis formados a frio
19. Edifício 3D com planta irregular
20. Flambagem distorcional por faixas finitas (terça e tesoura)
21. Detalhamento das vigas do Edifício 3D; detalhamento e DXF de pilares e sapatas
22. Laje lisa protendida 2D (faixas, hiperestático, punção com protensão)
23. Ligações metálicas (chapa simples) e placas de base
24. Consolo muito curto (atrito-cisalhamento) e viga-parede contínua
25. Recalque por adensamento (Terzaghi) e radier sobre base elástica
26. Correção de unidades em 5 abas antigas (consolo, viga-parede, reservatório, muro, galpão)

## Pendências

- [x] Calculadora carregando no navegador (GitHub Pages).
- [x] Piloto com o Verto — ele só olhou; sem ajustes registrados.
- [x] Publicar a versão 0.17.0 / 0.18.0 no GitHub Pages.
- [ ] Revisão normativa pelo Verto (`REVISAO_NORMATIVA.md`), prioridade: seções 1, 5, 8, 13, 14, 15, 18 e 19.
- [ ] Abrir um DXF gerado no CAD do Verto e ajustar o padrão de desenho.

## Próximos passos (backlog)

| # | Item | Por quê |
|---|------|---------|
| 1 | Correções da revisão normativa | Tirar os "CONFERIR" |
| 2 | Punção em pilares de borda e canto (Emenda 1:2026) | Falta em laje lisa, radier e aba Punção |
| 3 | Momento desbalanceado laje–pilar na laje lisa | Hoje os pilares não têm rigidez à flexão no modelo |
| 4 | Ancoragem de chumbadores no concreto | Completa a placa de base |
| 5 | Ligações rígidas (chapa de topo) e emendas | Completa galpão e tesoura |
| 6 | Desenho de formas (planta) do edifício | Complementa o DXF de armação |

## Limitações conhecidas (para não esquecer)

- Terça e tesoura: distorcional sem a restrição das telhas e sem o benefício de travamentos curtos; seção líquida e web crippling não verificados.
- Edifício irregular: malha ortogonal; núcleo em U/L não é peça única.
- Detalhamento: mesma largura em todos os apoios na calculadora; emendas de barras > 12 m só avisadas.
- Pilares: dimensionamento automático do edifício usa 2 combinações por lance (triagem), lance de 2 pavimentos; seções esbeltas (pilar-parede) demoram.
- Laje lisa: pilares em todos os cruzamentos, sem balanços; cabos em X concentrados e em Y distribuídos.
- Radier: Winkler (sem interação entre molas); pilares como cargas pontuais (momentos de pico).
- Adensamento: só primário, sob o centro, carga flexível.
- Vigas no edifício 3D: retangulares (sem mesa colaborante); fissuras e flecha não verificadas ali.
- Galpão: cpe do vento é entrada; área efetiva segue AISC 360-16 E7 (conferir NBR 8800:2024).
- Vento: tabela de S2 é a da edição 1988 (conferir se mudou em 2023); V0, S1, Ca são entradas.
- Protendida: faixa 1D sobre apoios lineares; perdas por porcentagem estimada.
- Muro de arrimo: sem água, sem coesão, terrapleno horizontal, sem estabilidade global.
- SAP2000/ETABS: script OAPI gerado, ainda não executado em Windows.

## Como retomar numa sessão nova

```bash
git clone https://github.com/schiozer/verto.ai && cd verto.ai
pip install -e motor            # numpy, scipy (+ opcionais: ifcopenshell, openseespy, matplotlib)
python3 -m pytest -q motor/tests
# depois de mudar o motor ou o app:
python3 app/src/build_bundle.py && python3 app/src/test_bundle.py
# republicar app/site/index.html e app/site/py_bundle.json no GitHub Pages
```

Regras do projeto: normas ABNT vigentes; nunca inventar coeficiente — quando não verificado no texto oficial, marcar
CONFERIR e registrar em `REVISAO_NORMATIVA.md`; todo módulo novo entra com teste contra solução independente;
resultados são estudo preliminar até a ART do engenheiro.
