#!/usr/bin/env bash
#SBATCH --job-name=b19_fig
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/b19/%x_%j.log
python codigo/figura_b19.py resultados/b19_estoques
python codigo/concordancia_b19.py resultados
