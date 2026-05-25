#!/bin/bash
#SBATCH --job-name=quaking # Job name
#SBATCH --mail-type=END,FAIL         # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=bdcarr@albany.edu  # Where to send mail
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=8            # Number of CPU cores per task
#SBATCH --mem=128gb                  # Total memory limit
#SBATCH --time=2:00:00              # Time limit hrs:min:sec
#SBATCH --output=quaking.log     # Standard output and error log

source ~/.bashrc
mkdir -p ../results

# Never change the all_genes path
python process_gene_list.py \
	--all_genes /network/rit/lab/shorrock_lab/BCarr/allen_brain/data/violin_data/genes.csv \
	--genes_of_interest ../data/genes.csv \
	--output_dir ../results

micromamba activate single_cell_expression # Just for webshot package
Rscript plot_violins.R

