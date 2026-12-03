---
name: fundacoes
description: Fundações com o motor verto_struct — sapata isolada rígida, bloco sobre 2/3/4 estacas (Blévot) e capacidade de carga de estacas por SPT (Aoki-Velloso, Décourt-Quaresma), NBR 6122:2022 e NBR 6118:2023.
---

# Fundações (verto_struct.design.foundations)

Repositório: schiozer/verto.ai, pasta `motor/`. Instalar: `pip install -e motor` (numpy, scipy).

## Funções
- `tensoes_solo(N, Mx, My, A, B)` — pressões de contato sem tração (fechadas no núcleo central; fora dele, equilíbrio numérico). Retorna σmáx, σmín, fração comprimida.
- `sapata_isolada(Nk, ap, bp, σadm, Concrete, Steel, Mxk, Myk)` — esforços de SERVIÇO; abas iguais; h ≥ (A−ap)/3 (NBR 6118 22.6.1); flexão CEB-70 em S1 (0,15·ap); compressão diagonal τ ≤ 0,27·αv·fcd.
- `bloco_estacas(Nd, n, ap, φe, Concrete, Steel, e, Mxd, Myd, Q_adm)` — esforços de CÁLCULO; bielas 45°–55°; tirante, As, tensões nas bielas (pilar e estaca), carga por estaca (bloco rígido).
- `capacidade_estaca(spt, solos, D, L, tipo, FS)` — um N_SPT e um tipo de solo por metro; sondagem 1 m abaixo da ponta; adota o menor Qadm.

## Fluxo
1. Esforços na base do pilar (motor de análise ou software). Sapata: serviço; bloco: cálculo (γf = 1,4).
2. Capacidade da estaca → `Q_adm` do bloco.
3. Validar com `validacao-estrutural`; os testes conferem o tirante de Blévot contra treliça 2D/3D do motor.
4. Memorial: `res["passos"]`.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 5)
FS = 2 e Rp/4 + Rl/1,3; σmáx ≤ 1,3·σadm e área comprimida ≥ 2/3; limites das bielas (1,4/1,75/2,1·Kr·fcd; 0,85·Kr·fcd); α/β de Décourt por tipo de estaca; armadura mínima de sapata 0,10 %.

## Fora do escopo
Recalques, sapatas associadas/de divisa com viga alavanca, blocos com 5+ estacas, resistência estrutural da estaca, tubulões. Resultados são estudo preliminar — exigem engenheiro habilitado com ART.

## Calculadora
Abas Sapata, Bloco e Estaca da Calculadora Estrutural Verto (artifact).
