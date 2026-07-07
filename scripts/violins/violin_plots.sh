#!/bin/bash
#SBATCH --job-name=violin_expression # Job name
#SBATCH --mail-type=END,FAIL         # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=bdcarr@albany.edu  # Where to send mail
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=8            # Number of CPU cores per task
#SBATCH --mem=128gb                  # Total memory limit
#SBATCH --time=2:00:00              # Time limit hrs:min:sec

source ~/.bashrc

REGION="$1"
OUTPUT_DIR="$2"
GENES_OF_INTEREST="$3"
ALL_GENES="$4"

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
python /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/process_gene_list.py \
	--all_genes "$ALL_GENES" \
	--gene_list "$GENES_OF_INTEREST" \
	--output_dir "$OUTPUT_DIR" \
	--region "$REGION" 

export OPENSSL_CONF=/dev/null # webshot's bundled PhantomJS uses an old OpenSSL that fails to parse the system openssl.cnf; point it at an empty config so it falls back to defaults
Rscript /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/violins/plot_violins.R

rm -f ./data/expression_matrix_raw_subset.csv # Cleaning up so we don't accumulate a ton of big expression matrix files
printf "Total: " >> results/excluded_subclasses_report.csv # Add this later to the R code for simplicity
awk -F, '{sum+=$NF} END {print sum}' results/excluded_subclasses_report.csv >> results/excluded_subclasses_report.csv
