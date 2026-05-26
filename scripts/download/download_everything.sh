#!/bin/bash
#SBATCH --job-name=download_single_cell # Job name
#SBATCH --mail-type=END,FAIL         # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=bdcarr@albany.edu  # Where to send mail
#SBATCH --ntasks=1                   # Run a single task
#SBATCH --cpus-per-task=16            # Number of CPU cores per task
#SBATCH --mem=0
#SBATCH --constraint=emerald_rapids # Forcing highest memory node
#SBATCH --time=96:00:00              # Time limit hrs:min:sec
#SBATCH --output=../../logs/download_single_cell.log     # Standard output and error log

source ~/.bashrc
micromamba activate allen_brain # This environment was created with pip install "abc_atlas_access[notebooks] @ git+https://github.com/alleninstitute/abc_atlas_access.git"

mkdir -p ../../data

#echo "download_tutorial.py:"
#python download_tutorial.py
#echo "download_mapping_files.py:"
#python download_mapping_files.py
#echo "select_cerebellum.py:"
#python select_cerebellum.py
#echo "add_metadata_cerebellum.py:"
#python add_metadata_cerebellum.py
#echo "select_dien.py:"
python select_dien.py
#echo "add_metadata_dien.py:" # This needs to be incorporated into main pipeline
#python add_metadata_dien.py
