---
name: muros-arrimo
description: Muro de arrimo de flexão (L ou T invertido) com o motor verto_struct: empuxo de Rankine, tombamento, deslizamento, tensões na base e armaduras de muro, talão e ponta (NBR 11682:2009, NBR 6118:2023).
---

# Muro de arrimo de flexão (verto_struct.design.retaining)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Função
`muro_flexao(H, hs, t_topo, t_base, ponta, talao, γs, φ', q, σadm, Concrete, Steel, delta_base, h_frente, fator_passivo)` — por metro de muro.
- Empuxo ativo de Rankine (Ka = tan²(45° − φ/2)) no plano vertical da extremidade do talão; sobrecarga Ka·q·H.
- Estabilidade: FS tombamento (≥ 2,0), FS deslizamento (≥ 1,5; μ = tan δ, padrão δ = 2/3·φ'; passivo da frente opcional e reduzido a 50 %), tensões na base (σméd ≤ σadm, σmáx ≤ 1,3·σadm, resultante no núcleo central).
- A sobrecarga q não entra como carga estabilizante sobre o talão; entra nas tensões da base.
- Estrutura: muro, talão e ponta como balanços; γf = 1,4; VRd1 sem estribos; fissuras em serviço; armadura do muro a meia altura (corte de barras).

## Fluxo
1. Pré-dimensionar: B ≈ 0,5 a 0,7·H; talão ≈ 2/3 de B; base ≈ H/10; muro no topo ≥ 20 cm.
2. Se o deslizamento não passar: aumentar o talão, criar um dente sob a base ou confirmar δ com o geotécnico.
3. Verificar estabilidade global (círculo de ruptura) à parte — não implementada.
4. Testes conferem FS, momentos e tensões com cálculo manual.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 9)
Fatores mínimos (NBR 11682:2009, em revisão), σmáx ≤ 1,3·σadm, δ = 2/3·φ', redução do passivo, γf = 1,4 no empuxo.

## Fora do escopo
Água no aterro (exige drenagem), terrapleno inclinado, coesão, solo estratificado, muro com contrafortes, empuxo sísmico, estabilidade global.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
