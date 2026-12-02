---
name: validacao-estrutural
description: Validação e auditoria computacional de resultados estruturais (Skill 06). Use antes de entregar qualquer resultado numérico ou ao conferir saídas de TQS, Eberick, SAP2000, ETABS ou de outro engenheiro.
---

# Validação e Auditoria Computacional (Skill 06)

Nenhum número sai sem passar pelos três níveis abaixo.

## Nível 1 — Consistência interna (automático)
`verto_struct.verification.check_all(res)` / `assert_all(res)`:
| Verificação | O que prova |
|---|---|
| Simetria de K | montagem correta (Maxwell-Betti) |
| Resíduo K·d − F | sistema resolvido |
| Equilíbrio global ΣFx, ΣFy, ΣM | cargas + reações + molas = 0 |
| Equilíbrio por barra | esforços de extremidade coerentes com a carga na barra |
| Energia U = W | trabalho externo = energia de deformação |
| Compatibilidade nó–barra | linha elástica integrada (M/EI) bate com translações e rotações nodais — prova que as cargas nodais equivalentes estão certas |
| Rótulas com momento nulo | condensação correta das liberações |
| 2ª ordem: ΣM + Σ N·Δv = 0 | identidade exata da formulação P-Δ |
3D: `verto_struct.frame3d.check_all3d` (simetria, resíduo, equilíbrio em 6 componentes, por barra, energia).
Também observar `res.cond` (número de condição): > 1e10 indica modelo quase hipostático ou rigidezes desproporcionais.

## Nível 2 — Referência independente
Ao menos uma, registrada com `verto_struct.verification.compare(nome, numérico, referência, rtol)`:
- Solução fechada (`verto_struct.analytical`: biapoiada, balanço, biengastada, engastada-apoiada,
  contínua 2 vãos, recalque, treliça, pórtico de Kleinlogel).
- Outro software (PyNite já validado no repositório; OpenSeesPy).
- Modelo simplificado (ex.: viga contínua isolada vs. pórtico; pilar isolado).
Tolerâncias: método exato vs. analítico ≤ 1e-6; MEF vs. analítico — reportar o erro e demonstrar convergência.

## Nível 3 — Julgamento de engenharia
- Ordem de grandeza (M ≈ qL²/8 a qL²/12; flecha ≈ L/250 a L/500 em serviço).
- Sentido das reações e forma da deformada coerentes com o carregamento.
- Simetria de resultados em estrutura e carga simétricas.
- 2ª ordem: amplificação P-Δ ≈ 1/(1 − 1/λcr) (λcr de `buckling`); divergência grande indica erro de modelo.
- Limites do modelo: 1ª ordem, linearidade, rigidez fissurada (NBR 6118) não considerada etc.

## MEF — convergência de malha
Rodar ao menos 3 malhas (h, h/2, h/4) com `verto_struct.fem.convergence.mesh_study`: valores, ordem observada,
Richardson e GCI. Só aceitar com variação < 2 % entre as duas mais finas e GCI < 1 % (`aceito`).
Não monitorar pontos singulares (sob pilar, sob carga concentrada/linear, cantos reentrantes).

## Auditoria de saída de software comercial
1. Extrair reações totais e comparar com a soma das cargas (equilíbrio global).
2. Reproduzir um elemento crítico em modelo simplificado no motor.
3. Divergência > 5 % → investigar vínculos, cargas, unidades e rigidezes antes de aceitar.

## Rastreabilidade
O memorial (`verto_struct.report.memorial`) registra versão do motor, versões de Python/NumPy,
data e hash do modelo. Arquivar memorial + script que gerou o resultado. Novo caso de validação
⇒ novo teste em `motor/tests/` no repositório.
