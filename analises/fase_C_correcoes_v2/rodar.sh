#!/usr/bin/env bash
# Abre a fila fora do RStudio, com um nucleo por processo.
#   bash rodar.sh        32 nucleos
#   bash rodar.sh 24     outro numero
# Para interromper: pkill -u $USER -f rodar_tudo.R; pkill -u $USER -f workRSOCK
cd "$(dirname "$0")" || exit 1
if pgrep -u "$USER" -f 'rodar_tudo\.R|workRSOCK' > /dev/null; then
  echo "Ja' ha' uma rodada aberta. Nada foi iniciado."; exit 1
fi
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 R_RANGER_NUM_THREADS=1
export RUMBLE_CORES="${1:-32}"
RS=/usr/bin/Rscript; [ -x "$RS" ] || RS=Rscript
mkdir -p resultados_fase_C
nohup setsid "$RS" -e 'source("rodar_tudo.R")' >> resultados_fase_C/fila.log 2>&1 &
echo "Fila iniciada com $RUMBLE_CORES nucleos. Acompanhe: tail -n 3 resultados_fase_C/fila.log"
