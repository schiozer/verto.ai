# Verto.AI — Roadmap

Atualizado em 05/12/2026. Motor `verto_struct` v0.16.0, 186 testes passando, calculadora com 22 abas.

Estado detalhado, etapas, pendências e backlog: ver também [`ROADMAP.md`](../../ROADMAP.md) na raiz.

## Pendências bloqueantes
- [ ] Confirmar que a calculadora carrega no claude.ai ("Motor pronto ✓"). Abas testadas só com motor simulado e pacote isolado.
- [ ] Piloto com o Verto (06/12): 2 ou 3 casos reais; anotar entrada, resultado, referência, diferença, tempo e dúvidas.
- [ ] Revisão normativa pelo Verto (`REVISAO_NORMATIVA.md`); prioridade: seções 1, 5, 8 e 13.

## Backlog (ordem sugerida)
1. Ajustes do piloto
2. Correções da revisão normativa
3. Terças, tesouras e perfis formados a frio (NBR 14762)
4. Edifício 3D com plantas irregulares
5. Laje lisa protendida 2D
6. Vigas: ancoragem, decalagem e detalhamento
7. Desenho de armação (DXF)
8. Ligações metálicas e placas de base
9. Consolo muito curto e viga-parede contínua
10. Recalque por adensamento e radier

## Limitações conhecidas
- Pilares no edifício: 2 combinações por lance, lance de 2 pavimentos.
- Vigas no edifício 3D: retangulares; fissuras e flecha não verificadas ali.
- Galpão: cpe é entrada; área efetiva segue AISC 360-16 E7 (conferir NBR 8800:2024).
- Vento: tabela S2 da edição 1988 (conferir 2023); V0, S1, Ca são entradas.
- Protendida: faixa 1D; perdas por porcentagem estimada.
- Muro de arrimo: sem água, sem coesão, terrapleno horizontal, sem estabilidade global.
- SAP2000/ETABS: script OAPI não executado em Windows.

## Como retomar
```bash
git clone https://github.com/schiozer/verto.ai && cd verto.ai
pip install -e motor
python3 -m pytest -q motor/tests
python3 app/src/build_bundle.py && python3 app/src/test_bundle.py
```

Regras: normas ABNT vigentes; nunca inventar coeficiente (marcar CONFERIR e registrar em `REVISAO_NORMATIVA.md`); todo módulo novo com teste contra solução independente; resultados são estudo preliminar até a ART.
