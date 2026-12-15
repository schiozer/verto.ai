# Calculadora estrutural do Verto

**Abrir:** https://schiozer.github.io/verto.ai/ (GitHub Pages; o artefato https://claude.ai/artifact/5EJTnb8TnQ3oPGQ8Pux2ea não carrega o motor)

Calcula no navegador com o motor `verto_struct` (pasta `app/`).

## Abas
Viga contínua, Pilar, Laje (MEF), Punção, Nervurada, Protendida, Laje lisa, Sapata, Bloco (2–9 estacas), Divisa, Associada, Estaca (SPT), Recalque (Schmertmann), Adensamento, Radier, Edifício 3D, Vento e γz, Galpão em aço, Terça, Tesoura, Ligação, Placa de base, Muro de arrimo, Consolo e dente, Viga-parede, Escada, Reservatório.

Novo na 0.18.0: distorcional por faixas finitas em Terça e Tesoura; DXF de armação em Pilar, Sapata (com esperas) e Edifício 3D (todas as vigas e pilares); abas Laje lisa, Adensamento, Radier, Ligação e Placa de base; consolo muito curto (atrito-cisalhamento) e viga-parede contínua; corrigidas as unidades de consolo (a), viga-parede (h), reservatório (b), muro (hs) e galpão (cpe).

Na 0.17.0: a aba Viga detalha a armadura e gera **DXF**; o Edifício 3D aceita **planta irregular**; Terça e Tesoura usam perfis formados a frio (NBR 14762).

## Como usar
1. Abrir o link e esperar "Motor pronto ✓" (1ª vez: 10–30 s; alguns cálculos com MEF baixam mais ~30 MB).
2. Preencher obra e engenheiro, escolher a aba, ajustar dados e tocar em **Calcular**.
3. Ver resultado e memorial; **Baixar memorial** ou **Copiar**.

Vírgula decimal; seções em cm; vãos em m; cargas em kN/m ou kN/m²; perfis em mm; solo em kPa. Sondagem: uma linha por metro, "N_SPT tipo de solo". V0, Ca e cpe são informados pelo engenheiro. Consolo, dente e viga-parede: cargas de cálculo.

## Importante
- Resultados são estudo preliminar; não substituem projeto com ART.
- Itens normativos a conferir: `REVISAO_NORMATIVA.md`.
- Atualização: `python3 app/src/build_bundle.py`, `python3 app/src/test_bundle.py` e republicar.
