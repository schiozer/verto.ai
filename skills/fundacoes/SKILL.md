---
name: fundacoes
description: Fundações com o motor verto_struct — sapata isolada, de divisa com viga alavanca e associada; blocos sobre 2 a 9 estacas (Blévot, CEB-70); capacidade de estacas por SPT; recalque por Schmertmann. NBR 6122:2022 e NBR 6118:2023.
---

# Fundações (verto_struct.design.foundations)

Repositório: schiozer/verto.ai, pasta `motor/`. Instalar: `pip install -e motor` (numpy, scipy).

## Funções
- `tensoes_solo(N, Mx, My, A, B)` — pressões de contato sem tração (fechadas no núcleo central; fora dele, equilíbrio numérico). Retorna σmáx, σmín, fração comprimida.
- `sapata_isolada(Nk, ap, bp, σadm, Concrete, Steel, Mxk, Myk)` — esforços de SERVIÇO; abas iguais; h ≥ (A−ap)/3 (NBR 6118 22.6.1); flexão CEB-70 em S1 (0,15·ap); compressão diagonal τ ≤ 0,27·αv·fcd.
- `bloco_estacas(Nd, n, ap, φe, Concrete, Steel, e, Mxd, Myd, Q_adm)` — esforços de CÁLCULO; bielas 45°–55°; tirante, As, tensões nas bielas (pilar e estaca), carga por estaca (bloco rígido).
- `capacidade_estaca(spt, solos, D, L, tipo, FS)` — um N_SPT e um tipo de solo por metro; sondagem 1 m abaixo da ponta; adota o menor Qadm.

## Parte 2 (verto_struct.design.foundations2)
- `sapata_divisa(N1, N2, l, p1, p2, σadm, Concrete, Steel, folga, razao, viga, alivio)`: iteração e = a/2 − (folga + px/2), R1 = N1·l/(l − e); viga alavanca resolvida pelo motor (reação residual em P1 ≈ 0 é o controle); P2 dimensionado com N2 − 50 %·ΔN.
- `sapata_associada(N1, N2, l, p1, p2, σadm, Concrete, Steel, viga)`: sapata centrada na resultante (σ uniforme), viga de rigidez pelo motor (M negativo entre pilares, positivo nos balanços), balanços transversais.
- `recalque_schmertmann(B, L, q, Df, spt, solos, γ, t)`: Iz de Schmertmann (1978) interpolado em L/B; E = α·K·N (Teixeira & Godoy, 1996); C1 e C2.
- `bloco_ceb70(Nd, n, ap, bp, φe, ...)`: 5 a 9 estacas (`arranjo_estacas`), flexão na seção S1 e compressão diagonal; cortante S2 não implementada.

## Parte 3 (verto_struct.design.foundations3)
- `recalque_adensamento(B, L, q, Df, camadas, NA, tempos)`: Terzaghi 1D sob o centro (Boussinesq/Newmark), Cr até σ'p e Cc depois, subcamadas ≤ 0,5 m, U(Tv) no tempo.
- `radier(Lx, Ly, h, pilares, k, σadm, Concrete, Steel)`: placa MITC4 sobre Winkler, pressão k·w, Wood-Armer, punção nos pilares internos, distorção angular.
- Detalhamento: `detailing.detalhar_sapata` (malha e esperas) e `io.dxf.sapata_dxf`.

## Fluxo
1. Esforços na base do pilar (motor de análise ou software). Sapata: serviço; bloco: cálculo (γf = 1,4).
2. Capacidade da estaca → `Q_adm` do bloco.
3. Validar com `validacao-estrutural`; os testes conferem o tirante de Blévot contra treliça 2D/3D do motor.
4. Memorial: `res["passos"]`.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 5)
FS = 2 e Rp/4 + Rl/1,3; σmáx ≤ 1,3·σadm e área comprimida ≥ 2/3; limites das bielas (1,4/1,75/2,1·Kr·fcd; 0,85·Kr·fcd); α/β de Décourt por tipo de estaca; armadura mínima de sapata 0,10 %; alívio de 50 % no pilar interno; K e α de Teixeira & Godoy; h ≥ c/2 nas sapatas com viga.

## Fora do escopo
Sapata trapezoidal, radier com balanços/vigas, cortante S2 do CEB-70 em blocos, resistência estrutural da estaca, tubulões. Resultados são estudo preliminar — exigem engenheiro habilitado com ART.

## Calculadora
Abas Sapata, Bloco e Estaca da Calculadora Estrutural Verto (artifact).
