#!/bin/bash
#SBATCH --job-name=cerebellum_mapping # Job name
#SBATCH --mail-type=END,FAIL         # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=bdcarr@albany.edu  # Where to send mail
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=16            # Number of CPU cores per task
#SBATCH --mem=100gb                  # Total memory limit
#SBATCH --time=96:00:00              # Time limit hrs:min:sec
#SBATCH --output=cerebellum_mapping.log     # Standard output and error log

source ~/.bashrc
micromamba activate single_cell_expression

python download_mapping_files.py
python map_kozareva_cerebellum.py
python compare_kozareva_cerebellum.py

