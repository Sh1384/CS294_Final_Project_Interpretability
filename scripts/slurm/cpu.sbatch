#!/bin/bash
#SBATCH --job-name=scsteer_cpu
#SBATCH --partition=cpu_high_mem,cpu_batch_high_mem,cpu_batch,cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=8:00:00
#SBATCH --output=/home/sgoudarzi/CS294_Final_Project_Interpretability/logs/%x_%j.log
# usage: sbatch --job-name=NAME scripts/slurm/gpu.sbatch scripts/01_extract.py --dataset tcell ...
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
export PYTHONUNBUFFERED=1 PYTHONPATH=$PWD/src
echo "CMD: $@"
/home/sgoudarzi/miniconda/bin/python -u "$@"
rc=$?
echo "EXIT=$rc $(date +%H:%M:%S)"
exit $rc
