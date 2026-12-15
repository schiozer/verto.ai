---
name: lajes-nervuradas-protendidas
description: Laje nervurada (uni e bidirecional, seção T, MEF equivalente) e faixa de laje protendida com cordoalha engraxada (balanceamento de cargas, hiperestáticos, tensões, ELU) com o motor verto_struct, NBR 6118:2023.
---

# Lajes nervuradas e protendidas (verto_struct.design.slabs_special)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Laje nervurada — `laje_nervurada(lx, ly, tipo, s_eixo, bw, h, hf, Concrete, Steel, bordas, g_rev, q, enchimento, uso)`
- Limites: hf ≥ máx(4 cm; livre/15), bw ≥ 5 cm; critério por espaçamento entre eixos (≤ 65 / 65–110 / > 110 cm).
- Bidirecional: placa MITC4 com espessura equivalente de mesma inércia por metro; momento por nervura = m·s; negativo só nas bordas engastadas.
- Unidirecional: nervura como viga T (apoiada/engastada nas pontas).
- Positivo: seção T (bf = mín(s; bw + 0,2L)); negativo: bw × h (aviso de maciçamento); cortante como laje (VRd1) ou viga; flecha Branson com seção T (α = 1,2) e αf.

## Faixa protendida — `faixa_protendida(vaos, h, Concrete, Steel, g_rev, q, cordoalha, perdas, k_bal, ...)`
- Pós-tração não aderente; cabo parabólico; P escolhida para equilibrar k_bal da carga permanente (w_b = 8Pf/L²), espaçamento múltiplo de 5 cm.
- Momentos de protensão pelo motor; hiperestático M_hip = M_b − P·e (testes: zero em vão isolado, linear entre apoios).
- Serviço: tensões −P/A ± M/W (frequente e quase permanente); pré-compressão 0,8–3,5 MPa.
- ELU: Δσp de cabo não aderente, γp 0,9/1,2 no hiperestático, armadura passiva complementar e mínima.

## Laje lisa protendida — `flatslab.laje_lisa_protendida(vx, vy, h, (c1, c2), Concrete, Steel, ...)`
Cabos concentrados nas linhas de pilares (X) e distribuídos (Y); cargas equivalentes na placa MITC4; faixas de pilar 0,25ℓ; hiperestático por pórtico; ELU com Δσp; punção nos pilares internos com ΣP·sen α.

## Itens CONFERIR (REVISAO_NORMATIVA.md, seções 12 e 18)
Limites geométricos e critérios por espaçamento; largura colaborante; σpi; perdas; Δσp; γp; critérios de tensão; armadura mínima passiva; 0,00075·h·ℓ em laje lisa.

## Fora do escopo
Punção em pilares de borda/canto e momento desbalanceado na laje lisa, perdas detalhadas, zonas de ancoragem, protensão aderente, vibração.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
