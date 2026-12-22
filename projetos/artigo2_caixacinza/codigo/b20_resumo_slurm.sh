#!/usr/bin/env bash
#SBATCH --job-name=b20_res
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/b20/%x_%j.log
python codigo/resumo_b20.py resultados/b20_estados
