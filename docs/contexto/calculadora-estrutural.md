# Calculadora estrutural do Verto

**Abrir:** https://claude.ai/artifact/5EJTnb8TnQ3oPGQ8Pux2ea

Calcula no navegador com o motor `verto_struct` (pasta `app/`).

## Abas
Viga contínua, Pilar, Laje (MEF), Punção, Nervurada, Protendida, Sapata, Bloco (2–9 estacas), Divisa, Associada, Estaca (SPT), Recalque (Schmertmann), Edifício 3D, Vento e γz, Galpão em aço, Muro de arrimo, Consolo e dente, Viga-parede, Escada, Reservatório, Terça, Tesoura.

Novo na 0.17.0: a aba Viga detalha a armadura e gera **DXF**; o Edifício 3D aceita **planta irregular**; Terça e Tesoura usam perfis formados a frio (NBR 14762), sem verificar flambagem distorcional nem ligações.

## Como usar
1. Abrir o link e esperar "Motor pronto ✓" (1ª vez: 10–30 s; alguns cálculos com MEF baixam mais ~30 MB).
2. Preencher obra e engenheiro, escolher a aba, ajustar dados e tocar em **Calcular**.
3. Ver resultado e memorial; **Baixar memorial** ou **Copiar**.

Vírgula decimal; seções em cm; vãos em m; cargas em kN/m ou kN/m²; perfis em mm; solo em kPa. Sondagem: uma linha por metro, "N_SPT tipo de solo". V0, Ca e cpe são informados pelo engenheiro. Consolo, dente e viga-parede: cargas de cálculo.

## Importante
- Resultados são estudo preliminar; não substituem projeto com ART.
- Itens normativos a conferir: `REVISAO_NORMATIVA.md`.
- Atualização: `python3 app/src/build_bundle.py`, `python3 app/src/test_bundle.py` e republicar.
