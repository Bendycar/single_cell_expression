#!/usr/bin/bash
# This script assumes you're launching it from a directory containing your gene list, where your results will be posted
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/pipeline.sh . \
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/cerebellum \
./your_gene_list_here.csv # Only change this line for most cases
