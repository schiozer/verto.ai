# Verto.AI — Roadmap

Atualizado em 05/12/2026. Motor `verto_struct` v0.16.0, 186 testes passando, calculadora com 22 abas.

## Onde estamos

| Peça | Estado |
|------|--------|
| Motor (`motor/verto_struct`) | Análise matricial 2D/3D, P-Δ, flambagem, MEF (placa, chapa, casca), dimensionamento NBR 6118 / 8800 / 7190, fundações, vento, estabilidade, elementos especiais, edifício 3D e galpão |
| Calculadora web | https://claude.ai/artifact/5EJTnb8TnQ3oPGQ8Pux2ea (Python no navegador via Pyodide) |
| Skills | 15 em `skills/` (propostas no claude.ai; salvar é decisão do Fabio) |
| Itens normativos a conferir | `REVISAO_NORMATIVA.md`, seções 1 a 13 (≈ 90 itens marcados CONFERIR) |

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

## Pendências antes de seguir (bloqueantes)

- [ ] **Confirmar que a calculadora carrega no claude.ai** — abrir o link e ver "Motor pronto ✓". Todas as abas foram
      testadas só com o motor simulado na página e com o pacote Python isolado (`app/src/test_bundle.py`); nenhuma
      foi aberta de verdade no navegador. Entre as versões de 03/12 20h e 04/12 21h o pacote estava incompleto
      (faltavam `combos`, `frame3d`, `membrane`); corrigido e coberto por teste.
- [ ] **Piloto com o Verto (domingo, 06/12)** — ver roteiro abaixo.
- [ ] **Revisão normativa pelo Verto** — percorrer `REVISAO_NORMATIVA.md` e marcar cada item: confirmado / corrigir.
      Prioridade: seções 1 (NBR 6118), 5 e 8 (fundações), 13 (aço) — são as mais usadas.

## Piloto de domingo — roteiro sugerido

1. Abrir a calculadora no computador que o Verto usa; confirmar "Motor pronto ✓".
2. Escolher 2 ou 3 casos reais já resolvidos por ele (com o resultado do software ou da planilha que usa hoje):
   uma viga contínua, um pilar, uma sapata ou bloco. Se houver, um prédio pequeno para a aba Edifício 3D.
3. Para cada caso, anotar: entrada que ele digitou, resultado da calculadora, resultado de referência, diferença,
   tempo gasto, onde travou ou não entendeu.
4. Perguntar: o memorial serve para o que ele entrega? Falta alguma aba? Unidades e nomes estão como ele usa?
5. Trazer as anotações para uma nova sessão — viram a próxima lista de ajustes.

## Próximos passos (backlog, em ordem sugerida)

| # | Item | Por quê |
|---|------|---------|
| 1 | Ajustes do piloto | Uso real manda nas prioridades |
| 2 | Correções da revisão normativa | Tirar os "CONFERIR" que o Verto validar ou corrigir |
| 3 | Terças, tesouras e perfis formados a frio (NBR 14762) | Completa o galpão (hoje só o pórtico) |
| 4 | Edifício 3D com plantas irregulares | Pilares de seções diferentes, pilares-parede/núcleo, vigas só onde houver, entrada por tabela |
| 5 | Laje lisa protendida 2D | Faixas de pilares e centrais, punção com protensão |
| 6 | Vigas: ancoragem, decalagem e detalhamento | Hoje a aba Viga e o Edifício 3D param na armadura necessária |
| 7 | Desenho de armação (DXF) | Saída para o CAD do Verto |
| 8 | Ligações metálicas e placas de base | Completa o galpão e estruturas de aço |
| 9 | Consolo muito curto (atrito-cisalhamento) e viga-parede contínua | Lacunas da etapa 12 |
| 10 | Recalque por adensamento (argilas) e radier | Lacunas de fundações |

## Limitações conhecidas (para não esquecer)

- Pilares: dimensionamento automático do edifício usa 2 combinações por lance (triagem), lance de 2 pavimentos.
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
# republicar app/site/index.html e app/site/py_bundle.json no artifact 223ffc21-557f-4593-82b7-8a3ec91f377f
```

Regras do projeto: normas ABNT vigentes; nunca inventar coeficiente — quando não verificado no texto oficial, marcar
CONFERIR e registrar em `REVISAO_NORMATIVA.md`; todo módulo novo entra com teste contra solução independente;
resultados são estudo preliminar até a ART do engenheiro.
