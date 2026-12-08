#!/usr/bin/bash

### Setup
Rscript write_gene_lists.R

mkdir -p 8wks_mouse_cerebellum
mkdir -p 16wks_mouse_cerebellum
mkdir -p 65wks_mouse_cerebellum
mkdir -p mouse_KI
mkdir -p human_cerebellum
mkdir -p ASO_rescue

mv 8wk_genes.csv 8wks_mouse_cerebellum
mv 16wk_genes.csv 16wks_mouse_cerebellum
mv 65wk_genes.csv 65wks_mouse_cerebellum
mv mouse_KI_genes.csv mouse_KI
mv human_genes.csv human_cerebellum
mv ASO_rescued_genes.csv ASO_rescue

### Plotting 

# Heatmap with percent transformation
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./8wks_mouse_cerebellum/8wk_genes.csv \
	--output-dir ./8wks_mouse_cerebellum \
	--transform percent \
	--species mouse

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./16wks_mouse_cerebellum/16wk_genes.csv \
	--output-dir ./16wks_mouse_cerebellum \
	--transform percent \
	--species mouse

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./65wks_mouse_cerebellum/65wk_genes.csv \
	--output-dir ./65wks_mouse_cerebellum \
	--transform percent \
	--species mouse

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./mouse_KI/mouse_KI_genes.csv \
	--output-dir ./mouse_KI \
	--transform percent \
	--species mouse

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./human_cerebellum/human_genes.csv \
	--output-dir ./human_cerebellum \
	--transform percent \
	--species human

/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./ASO_rescue/ASO_rescued_genes.csv \
	--output-dir ./ASO_rescue \
	--transform percent \
	--species mouse
