# Calculadora estrutural (web) — Verto.AI

Página única para o Verto usar sem instalar nada: viga contínua, pilar, laje (MEF), punção, sapata isolada, de divisa e associada, bloco sobre 2 a 9 estacas, capacidade de estaca (SPT), recalque, edifício 3D, laje nervurada, laje protendida, galpão em aço, vento com γz, muro de arrimo, consolo, dente Gerber, viga-parede, escada e reservatório, com diagramas,
armaduras sugeridas e memorial para baixar/copiar. Os cálculos rodam no navegador (Pyodide) com o próprio
motor `verto_struct` — o mesmo dos testes automáticos.

- `site/index.html` — a página (publicada como artifact no claude.ai).
- `site/py_bundle.json` — código Python do motor usado pela página (gerado).
- `src/verto_app.py` — camada de entrada/saída JSON sobre o motor.
- `src/build_bundle.py` — **rodar sempre que o motor ou o verto_app mudar**: `python3 app/src/build_bundle.py`.

Teste rápido da camada em CPython:
```bash
python3 -c "import sys,json; sys.path[:0]=['motor','app/src']; import verto_app as A; print(A.run('puncao', json.dumps({'Fsd':600,'c1':.4,'c2':.4,'d':.17,'rho_x':.8,'rho_y':.8,'fck':30})))"
```
Resultados: estudo preliminar; itens pendentes em `REVISAO_NORMATIVA.md`.

Depois de mudar o motor: `python3 app/src/build_bundle.py` e `python3 app/src/test_bundle.py` (roda todas as abas só com os arquivos do pacote, como no navegador). O teste `motor/tests/test_app_bundle.py` faz o mesmo no pytest.
