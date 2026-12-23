# Fase C: analises exigidas pelo orientador (V2)

AVISO: scripts escritos sem R disponivel, SEM TESTE. Sempre rode primeiro em SMOKE.

## Antes
1. Instale o RUMBLE do clone atual (branch `correcoes-orientador-v2`):
   `devtools::document(); devtools::install()` (e `devtools::check()` quando puder).
2. Sessao R dedicada, working directory = esta pasta (para os scripts 01-06) ou
   `fase_B_analises_oficiais/` (para o 04_controle_negativo_10_sementes.R).
3. PC na tomada, sem suspensao, feche programas pesados (16 GB de RAM).

## Ordem
| # | Script | O que responde | Tempo (estimativa; o log projeta apos a 1a unidade) |
|---|--------|----------------|------|
| B04 | `fase_B_analises_oficiais/04_controle_negativo_10_sementes.R` | mais permutacoes de rotulo (10 sementes x 2 coortes; 2 ja feitas) | longo (dias; SHAP "fast") |
| 01 | `01_nested_cv_repetido.R` | CV aninhada repetida + IC | horas a dias (REPEATS=10) |
| 02 | `02_ablacao_vazamento.R` | efeito do vazamento (within/global/supervisionado, real vs permutado) | horas a dias |
| 03 | `03_siamcat_mesmas_dobras.R` | SIAMCAT nas mesmas dobras (depende do 02 para a tabela lado a lado) | horas |
| 04 | `04_simulacao_sinal_conhecido.R` | recuperacao de biomarcadores com sinal conhecido | horas (SHAP) |
| 05 | `05_leave_one_cohort_out.R` | LOCO com varias coortes cMD | horas |
| 06 | `06_sensibilidade_profundidade.R` | sensibilidade a profundidade (rarefacao) | horas |
| 07 | `07_variantes_nas_mesmas_dobras.R` | de onde vem a diferenca para o SIAMCAT (ensemble, busca do RF, transformacao, prevalencia, balanceamento) | horas |
| 08 | `08_loco_variantes.R` | confirmacao das variantes em coortes de fora (depende do 05) | horas a dias |

Cada script: 1) `SMOKE <- TRUE` (minutos); 2) `SMOKE <- FALSE` com REPEATS=1 e veja a projecao no log; 3) rodada completa. Todos retomam de onde pararam (pasta `done/`). Erros por unidade vao para `erros_*.txt` e o script segue.

## Quando terminar
Mande a pasta `resultados_fase_C/` (e `resultados_complementares/negative_control/`) e eu integro os numeros no texto EN/PT.
Atencao: se uma analise nao puder rodar, me avise para eu declarar a limitacao no texto em vez de deixar a lacuna.
