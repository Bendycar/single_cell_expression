#!/bin/bash
#SBATCH --job-name=heatmap # Job name
#SBATCH --mail-type=END,FAIL         # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=bdcarr@albany.edu  # Where to send mail
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=8            # Number of CPU cores per task
#SBATCH --mem=128gb                  # Total memory limit
#SBATCH --time=2:00:00              # Time limit hrs:min:sec

source ~/.bashrc

REGION="$1"
OUTPUT_DIR="$2"
GENES_OF_INTEREST_DIR="$3"
ALL_GENES="$4"
TRANSFORM="$5"

cd "$OUTPUT_DIR"

mkdir -p ./data
mkdir -p ./results
mkdir -p ./figures
mkdir -p ./logs

micromamba activate allen_brain # Need to remove this line if I'm sharing this because people may have conda 
# Just make it clear in the documentation that you need to be in the proper environment before launching

# I might not really even need to pass in output dir for the python script at this point, since I just cd there and can make everything a relative path
# Assuming the python script is never used outside the pipeline, which I think is a fair assumption 
#
python /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/process_gene_dir.py \
	--all_genes "$ALL_GENES" \
	--data_dir "$GENES_OF_INTEREST_DIR" \
	--output_dir "$OUTPUT_DIR" \
	--region "$REGION" 

#micromamba deactivate # In the future all of this will be put under one environment, with an env file for reproducibility
Rscript /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/plot_heatmaps_multi.R "$TRANSFORM" "$GENES_OF_INTEREST_DIR"

#rm -f ./data/expression_matrix_raw_subset.csv # Cleaning up so we don't accumulate a ton of big expression matrix files
# This won't work in this format, fix later
printf "Total: " >> results/excluded_subclasses_report.csv # Add this later to the R code for simplicity
awk -F, '{sum+=$NF} END {print sum}' results/excluded_subclasses_report.csv >> results/excluded_subclasses_report.csv
