# Verto.AI — Engenharia Estrutural Computacional

Ferramentas de cálculo estrutural com validação obrigatória, para apoiar o trabalho do Verto.

```
verto.ai/
├── app/                   # calculadora web para o Verto (Pyodide): viga, pilar, laje, punção
├── motor/                 # pacote Python verto_struct (análise matricial 2D/3D) + testes + exemplos
└── skills/                # instruções das skills (Claude)
    ├── engenharia-estrutural-computacional/   # orquestrador + padrões Python (Skills 00/01)
    ├── analise-estrutural-matricial/          # Skill 02
    ├── elementos-finitos/                     # Skill 03
    ├── dimensionamento-concreto/              # Skill 04
    ├── dimensionamento-aco-madeira/           # Skill 04b
    ├── integracao-software/                   # Skill 05
    └── validacao-estrutural/                  # Skill 06
```

## Roadmap
| Etapa | Conteúdo | Status |
|---|---|---|
| 1 | Fundação: modelo, álgebra linear, testes, rastreabilidade | ✅ |
| 2 | Motor estrutural: pórticos/treliças 2D e 3D, rótulas, cargas na barra, temperatura, P-Δ, flambagem | ✅ |
| 3 | MEF: placas MITC4, chapas QM6, cascas (OpenSeesPy), convergência (Skill 03) | ✅ |
| 4a | Dimensionamento de concreto armado NBR 6118:2023 + Em.1:2026 (Skill 04) | ✅ |
| 4b | Aço NBR 8800:2024, madeira NBR 7190-1:2022, torção, pilares esbeltos | ✅ |
| 5 | Integração: JSON, IFC4, SAP2000/ETABS OAPI + auditoria (Skill 05) | ✅ (OAPI a validar em Windows) |
| 6 | Calculadora web (Pyodide) para o Verto | ✅ |
| 7 | Fundações NBR 6122:2022: sapata, bloco (Blévot), estacas (Aoki-Velloso, Décourt-Quaresma) | ✅ |
| 8 | Vento NBR 6123:2023 e estabilidade global (γz, α) | ✅ |
| 9 | Escadas e reservatórios retangulares | ✅ |
| 10 | Fundações parte 2: divisa com viga alavanca, associada, recalque (Schmertmann), blocos 5–9 estacas (CEB-70) | ✅ |
| 11 | Muro de arrimo de flexão | ✅ |
| 12 | Consolo curto, dente Gerber e viga-parede (bielas e tirantes) | ✅ |
| 13 | Edifício 3D — análise global (diafragma, vento com torção, desaprumo, γz, cargas na fundação) | ✅ |
| 14 | Laje nervurada (uni e bidirecional) e faixa de laje protendida (cordoalha engraxada) | ✅ |
| 15 | Galpão em aço — pórtico de alma cheia (NBR 8800 + NBR 6123) | ✅ |
| 16 | Edifício 3D → dimensionamento automático de pilares e vigas; solver de seção 2–5× mais rápido | ✅ |
| 17–19 | Detalhamento de vigas e DXF; terças e tesouras a frio; edifício com planta irregular | ✅ |
| 20 | Flambagem distorcional por faixas finitas | ✅ |
| 21 | Detalhamento das vigas do edifício; DXF de pilares e sapatas | ✅ |
| 22 | Laje lisa protendida 2D | ✅ |
| 23 | Ligações metálicas e placas de base | ✅ |
| 24 | Consolo muito curto e viga-parede contínua | ✅ |
| 25 | Adensamento e radier | ✅ |

Calculadora: https://schiozer.github.io/verto.ai/

Começo rápido: ver `motor/README.md`.

> **Revisão normativa pendente:** ver [REVISAO_NORMATIVA.md](REVISAO_NORMATIVA.md). Até a conferência pelo Verto, resultados são estudo preliminar.
