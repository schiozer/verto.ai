---
name: vento-estabilidade
description: Vento em edifícios (NBR 6123:2023) e estabilidade global γz/α (NBR 6118:2023, 15.5) com o motor verto_struct: forças por pavimento, pórtico de contraventamento, deslocamento em serviço.
---

# Vento e estabilidade global (verto_struct.design.wind / stability)

Repositório: schiozer/verto.ai, pasta `motor/`.

## Funções
- `forcas_vento(V0, alturas, largura, Ca, categoria, S1, grupo_s3, profundidade)`: S2 = b·Fr·(z/10)^p, Vk = V0·S1·S2·S3, q = 0,613·Vk², F = Ca·q·Ae por pavimento (meia altura acima e abaixo). V0, S1 e Ca são ENTRADAS (mapa e ábacos da norma), nunca estimados.
- `estabilidade_global(n_pav, pe_direito, vaos, pilar, viga, Concrete, gk, qk, Hk, psi0, tipo_contraventamento)`: gera e resolve o pórtico plano no motor.
  - γz: rigidez reduzida (vigas 0,4·Eci·Ic, pilares 0,8·Eci·Ic), combinação γf·(G + W + ψ0·Q).
  - α: pilar equivalente com o mesmo deslocamento de topo (Ecs·Ic bruto); α1 = 0,2 + 0,1n (n ≤ 3) ou 0,5 / 0,6 / 0,7.
- `portico_plano(...)`: modelo para outras análises (P-Δ: `solve(m, second_order=True)`).

## Fluxo
1. Forças por pavimento para cada direção do vento (0° e 90°) e para cada fachada.
2. Dividir entre os pórticos de contraventamento (pórticos iguais; senão, modelar em 3D com `frame3d`).
3. γz ≤ 1,1: nós fixos; 1,1 < γz ≤ 1,3: esforços horizontais × 0,95·γz; γz > 1,3: enrijecer ou fazer P-Δ com não linearidade física.
4. Deslocamento em serviço: ψ1·δk ≤ H/1700.
5. Os testes conferem γz com a análise P-Δ do próprio motor (diferença < 3 %).

## Itens CONFERIR (REVISAO_NORMATIVA.md, seção 6)
Tabela de S2 (b, p, Fr) e de S3 na edição 2023; α1; o fator 0,95·γz e o limite de 1,3; o limite H/1700 com ψ1 = 0,3.

## Fora do escopo
Efeitos dinâmicos (prédios esbeltos, período > 1 s), torção e excentricidade do vento, desaprumo global (15.4: comparar com o vento), pórticos irregulares.
Resultados são estudo preliminar e exigem engenheiro habilitado com ART.
