#!/bin/bash
#SBATCH --job-name=single_cell_violin_plot # Job name
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=9            # Number of CPU cores per task
#SBATCH --mem=128gb                  # Total memory limit
#SBATCH --time=1:00:00              # Time limit hrs:min:sec
#SBATCH --output=single_cell_violin_plot.log     # Standard output and error log

/usr/bin/time -v ./pipeline.sh

