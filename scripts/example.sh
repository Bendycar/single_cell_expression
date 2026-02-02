#!/usr/bin/bash
#SBATCH --job-name=single_cell_expression # Job name
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=16            # Number of CPU cores per task
#SBATCH --mem=256gb                  # Total memory limit
#SBATCH --time=6:00:00              # Time limit hrs:min:sec
#SBATCH --output=single_cell_expression.log

# This script assumes you're launching it from a directory containing your gene list, where your results will be posted
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/pipeline.sh . \
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/cerebellum \
./example_input.csv # Only change this line for most cases
