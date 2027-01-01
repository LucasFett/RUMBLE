# Fase C: analises exigidas pelo orientador (V2)

Os scripts da fila (`rodar_tudo.R`) foram testados em modo SMOKE. A fila repete o SMOKE no servidor antes da rodada longa.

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
| 05 | `05_leave_one_cohort_out.R` | **NAO USAR**: a ThomasAM_2019_c repete 80 amostras da YachidaS_2019. Ver 08 | -- |
| 06 | `06_sensibilidade_profundidade.R` | sensibilidade a profundidade (rarefacao) | horas |
| 07 | `07_variantes_nas_mesmas_dobras.R` | de onde vem a diferenca para o SIAMCAT: CLR ou log nos dois pacotes, ensemble, busca do RF, prevalencia, balanceamento | horas |
| 08 | `08_loco_variantes.R` | LOCO sem as amostras repetidas; decide o padrao do pacote. **Substitui o 05** | horas |
| 09 | `09_vazamento.R` | quanto o vazamento infla, com e sem protecao, nos dois pacotes | horas |
| 10 | `10_estudos_de_caso_log.R` | estudos de caso com CLR e prevalencia minima de 5% (decisao do 08; o nome do arquivo e' antigo), e a transferencia entre as coortes | cerca de um dia |
| 11 | `11_consenso_repetido.R` | analise completa (com SHAP) repetida com 10 sementes: intervalos da frequencia de selecao, estabilidade do consenso contra cada modelo, transferencia repetida | horas |
| 12 | `12_pseudocontagem_desbalanceamento.R` | pseudocontagem com novo treino; desbalanceamento em 10 subamostras | menos de 1-2 h |
| 13 | `13_busca_do_xgboost.R` | a busca `xgb_tuning = "adaptive"` melhora o XGBoost e o consenso? E o SIAMCAT global com prevalencia de 5% | horas |
| 14 | `14_siamcat_de_fabrica.R` | o SIAMCAT com a configuracao do tutorial vai melhor por filtrar e normalizar tudo antes de dividir? Usa as dobras do 07 e as contagens do 10; nao precisa do RUMBLE | 35 min em 2 nucleos |
| 15 | `15_frequencia_sem_zeros.R` | a frequencia de selecao e o Jaccard entre folds mudam quando taxons de importancia zero deixam de contar? So' rele o SHAP salvo pelo 10; nao roda modelos | poucos minutos |
| -- | `rodar.sh` | abre a fila no Terminal, com o limite de nucleos: `bash rodar.sh` | -- |
| -- | `rodar_tudo.R` | SMOKE de todos e depois a fila completa (07, 09, 08, 04, 12, 11, 10) | -- |

Cada script: 1) `SMOKE <- TRUE` (minutos); 2) `SMOKE <- FALSE` com REPEATS=1 e veja a projecao no log; 3) rodada completa. Todos retomam de onde pararam (pasta `done/`). Erros por unidade vao para `erros_*.txt` e o script segue.

## Quando terminar
Mande a pasta `resultados_fase_C/` (e `resultados_complementares/negative_control/`) e eu integro os numeros no texto EN/PT.
Atencao: se uma analise nao puder rodar, me avise para eu declarar a limitacao no texto em vez de deixar a lacuna.
