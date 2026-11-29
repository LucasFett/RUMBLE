# Fase B — Execuções com dados reais (resultados oficiais)

Pasta dedicada às execuções reais do RUMBLE que vão gerar os números que
substituem a Seção de Resultados do manuscrito (ver `RUMBLE_status_geral.md`
e o documento "RUMBLE — Alterações de código e execuções de análise
pendentes (v14)", ambos no projeto Claude, para o contexto completo de por
que cada item existe).

Esta pasta fica **fora** de `RUMBLE_clone_real/` de propósito: aqui só
entram scripts de execução e os resultados que eles geram (arquivos
grandes, não versionados no git do pacote) -- o pacote em si (código-fonte,
testes) continua isolado em `RUMBLE_clone_real/`.

## Pré-requisito

Antes de rodar **qualquer** script desta pasta, confirme que
`RUMBLE_clone_real` está com todas as correções da Fase A instaladas:

```r
# dentro de RUMBLE_clone_real/
devtools::document()
devtools::install()
source("teste_completo_commit2.R")   # precisa terminar em "TUDO OK"
```

## Roteiro (na ordem sugerida)

| # | Script | O que faz | Status |
| --- | --- | --- | --- |
| 01 | `01_rerun_zeller_wirbel.R` | Rerun completo de Zeller (2014) e Wirbel (2018) via `curatedMetagenomicData`, Wilcoxon como método de DA. **Obrigatório e bloqueante** -- consequência direta da correção da ordem CLR/prevalência do commit 1; toda a Seção de Resultados do artigo depende destes dois runs. | Pronto para rodar |
| 02 | *(a criar)* | Controle negativo por permutação de rótulos (item 1 do v14) -- roda o pipeline completo com `outcome_var` permutado, `metric_cutoffs = NULL`, n=10 sementes diferentes, reporta Spearman/Kendall (treino vs. teste) como distribuição nula. | Pendente |
| 03 | *(a criar)* | Sensibilidade ao pseudocount (item 2) -- reanalisa as duas coortes com `pseudocount = 1e-3, 1e-6, 1e-9`; Fase 1 (sem treinar modelo, só compara os valores CLR) primeiro, Fase 2 (reanálise completa) só se a Fase 1 mostrar efeito relevante. | Pendente (desbloqueado pelo item 0.1, já feito) |
| 04 | *(a criar)* | Predição de transferência entre coortes (item 3) -- usa `RUMBLE_crossCohort()` (já implementada em `R/cross_cohort.R`) com os `_trained_fold_models.rds` reais gerados pelo script 01, treinando em uma coorte e testando na outra, nos dois sentidos. | Pendente (precisa do script 01 já ter rodado) |
| 05 | *(a criar)* | Teste de estresse com desbalanceamento de classes (item 4) -- subamostra artificialmente uma coorte (ex. 80/20) e compara os três modos de `class_balance_method`. | Pendente |
| -- | -- | Benchmark SIAMCAT + comparação qualitativa TENTACLES (item 10) -- execução de análise externa, fora do RUMBLE. | Pendente, fora deste fluxo |

Cada script "a criar" será adicionado aqui conforme formos chegando nele --
por enquanto só o 01 está pronto, que é o pré-requisito de todos os outros
(sem ele não existem `_trained_fold_models.rds` reais para nada depender).

## Sobre o script 01

Adaptado do script de referência que você mostrou (versão "servidor 8
cores"), com as seguintes correções/adições:

- **Removido `normalization_method = "clr"`** -- esse parâmetro não existe
  em `RUMBLE()` (o CLR é sempre aplicado internamente, não é
  configurável). Deixar essa linha causaria
  `Error in RUMBLE(...) : unused argument (normalization_method = "clr")`
  assim que `RUMBLE()` fosse chamada.
- `seed = 42L` passado explicitamente para `RUMBLE()` (antes só havia
  `set.seed(42)` externo) -- redundante com o default da função, mas deixa
  auditável no próprio script qual seed foi usada nesta rodada oficial.
- Registro de reprodutibilidade (`sessionInfo()`, informações de hardware,
  horário de início/fim e tempo decorrido de cada coorte) salvo em
  `resultados/session_info_inicio.txt` e `resultados/session_info_fim.txt`
  -- útil para o Material Suplementar do artigo. Deliberadamente **não**
  usa `sink()` para não arriscar interferir na visibilidade do console
  numa rodada de várias horas -- só escreve arquivos pontuais no início e
  no fim.
- `n_cores = 8` mantido do script original -- sua máquina tem 12 núcleos
  físicos, então sobra folga para uso normal do computador durante a
  rodada. Se a RAM apertar (acompanhe o Gerenciador de Tarefas), troque
  só esse número para 6 e rode de novo -- perde pouco em tempo de parede
  e ganha bastante folga de memória.

**Antes de rodar:** abra este script no RStudio, confirme que o working
directory está nesta pasta (`Session > Set Working Directory > To Source
File Location` -- o script confere isso sozinho e para com um erro claro
se não estiver certo), e então rode com
`source("01_rerun_zeller_wirbel.R")`. Deixe o notebook na tomada e
desative reinicialização automática do Windows Update -- a rodada
completa (duas coortes, `outer_folds = 3`, `grid_size` default 30, SHAP
`"exact"`) pode levar várias horas.

Os resultados de cada coorte vão para
`resultados/results_zeller_wilcoxon_nested_lv5/` e
`resultados/results_wirbel_wilcoxon_nested_lv5/`, incluindo o
`_trained_fold_models.rds` de cada uma -- é esse arquivo que o script 04
(`RUMBLE_crossCohort()`) vai consumir depois.
