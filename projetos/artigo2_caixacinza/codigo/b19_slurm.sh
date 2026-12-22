#!/usr/bin/env bash
#SBATCH --job-name=b19_est
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/b19/%x_%A_%a.log
export FIM=263 RESID=0 NTHREADS=8 CENSURA=corte ESTOQUES=1
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" tarefas/b19_estoques.txt)
echo "[b19] tarefa $SLURM_ARRAY_TASK_ID: $L"
python codigo/roda.py $L
