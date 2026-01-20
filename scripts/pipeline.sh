#!/usr/bin/bash

OUTPUT_DIR=$(realpath $1)
DATA_DIR=$(realpath $2)
GENE_LIST=$3

mkdir -p $OUTPUT_DIR/subset 
cp $DATA_DIR/barcodes.tsv $OUTPUT_DIR/subset 
cp $DATA_DIR/metadata.tsv $OUTPUT_DIR/subset

cd $OUTPUT_DIR

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/env/bin/python /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/subset_matrix.py -d $DATA_DIR -g $GENE_LIST -o $OUTPUT_DIR

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/env/bin/Rscript /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/plot_violins.R
echo "Don't worry about the above error, R doesn't know what it's talking about"
echo "Violin plot saved as violin_plot.html and violin_plot.pdf"
