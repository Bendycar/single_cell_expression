Gene expression violin plot pipeline
Made by: Ben Carr, Shorrock Lab
2025/12/27

### Quick Start ###
If you want to just skip to the good stuff, simply create a directory with your gene list, then run a shell script based on example.sh in the scripts directory
You should be able to keep the first two lines the same, and just provide the path to your gene list csv as the final argument

### BACKGROUND ###

This is a pipeline for producing violin plots depicting the average expression across a provided set of genes per cell type.
All single cell data is taken from Kozareva et al., 2021: "A transcriptomic atlas of mouse cerebellar cortex comprehensively defines cell types"

The main input for this pipeline is a list of genes of interest. This may be the result of a bulk RNA-seq experiment investigating differntial expression, alternative splicing, or any
other analysis that yields a list of genes. This should be stored as a csv with the list of genes in the first column, with no header.

The single cell data for the mouse cerebellum is provided here. Other datasets may be used, provided that they are downloaded and organized in th same manner as described below.

### DATA ###

All single cell files were downloaded from the following link:

```
https://singlecell.broadinstitute.org/single_cell/study/SCP795/a-transcriptomic-atlas-of-the-mouse-cerebellum?genes=Itpr1%2CKcnma1%2CBcas1%2CTrpc3&cluster=adult_cerebellum&spatialGroups=--&annotation=cluster--group--study&subsample=100000&consensus=mean&tab=dotplot#study-summary

```
The following raw data files were selected:

    - barcodes_cerebellum.tsv -> renamed to barcodes.tsv
    - cb_adult_dev_all_hum_metadata.tsv -> renamed to metadata.tsv
    - gene_sorted-raw_matrix.mtx.gz -> renamed to matrix.mtx
    - genes_cerebellum.tsv -> renamed to genes.tsv

These files represent the raw counts of all genes from a 10X single cell sequencing run. 
They are loaded by the plot_violins.R script using the Read10X function from the Seurat package, which necessitated renaming the files to be recognized by this function.
If using your own single cell dataset, they will need to be renamed in the same manner.

### USAGE ###

Run pipeline.sh with the following arguments:

```
$pipeline.sh $OUTPUT_DIR $DATA_DIR $GENES_OF_INTEREST
```

An example of a recent run is below (also here in ./scripts/example.sh):

```
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/pipeline.sh . \
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/cerebellum \
./all_SE_events.csv
```

In this case, I was already in a results folder within my personal directory, so simply used "." for the output directory and called the script with an absolute path.
For most runs, you should be able to keep the top two lines identical and only change the last argument (the path to your gene list).
The full pipeline should run in about 2-5 minutes, depending on the length of the gene list.
After running, there should be a directory titled "subset" that contains the cerebellum single-cell data, subsetted to include only your genes of interest. 
The final result is violin_plots.html, which contains an interactively plotly figure that can be opened in any web browser, then saved with plotly's interactive GUI.
This pipeline also exports a pdf version of the same plot. However, the dimensions of this version are slightly different, and in my opinion worse.
I tried a few ways to fix this, but the simplest thing to do is just open the html file and use your web browser's print to pdf feature.
This should produce a full resolution, high quality pdf that is more aesthetically pleasing than the pdf version automatically saved bu the pipeline.

### TROUBLESHOOTING ###

It is possible that an unusual or non-standard gene name will cause issues due to not being included in the single-cell cerebellum dataset. 
Although I have never encountered this, it seems possible if genes are formatted improperly, such as including spaces in a gene name.
If you encounter any issues that you cannot resolve yourself, please feel free to email me: bdcarr@albany.edu
