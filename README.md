Gene expression violin plot pipeline
Ben Carr, Shorrock Lab
December 2025


### Getting Started ###
You will need conda / mamba installed. 
Create and activate the conda environment for this pipeline:

```
conda env create -f env.yaml
conda activate single_cell_expression
```

### Usage ###

Run pipeline.sh with the following arguments:

```
$pipeline.sh $OUTPUT_DIR $DATA_DIR $GENES_OF_INTEREST
```

The genes of interest file must meet the following requirements:

    - File type: xlsx, xls, xlsm, xlsb, txt, tsv, csv
    - Must contain one gene NAME (not Ensembl ID) per row
    - MUST contain a header row (if it does not, the first gene on your list will be removed)

Refer to scripts/example_input.csv for a file that would work well with this pipeline.

Note that all data besides the first column is removed by the pipeline.

Refer to example.sh for a fully functional and easy to modifiy example script.
If you are running this on the UAlbany HPC, you can run the whole pipeline by simply copying example.sh to your desired output directory,
changing the last line to point towards your gene of interest file, and calling 

```
$ ./example.sh
```
on the command line.
If all you need is a quick plot generation using the mouse cerebellum dataset, simply copy this script into your output directory and edit the final line to contain the file path to your gene of interest csv

The full pipeline should run in about 2-5 minutes, depending on the length of the gene list.
After running, there will be a directory titled "subset" that contains the cerebellum single-cell data, subsetted to include only your genes of interest. 
The final result is violin_plots.html, which contains an interactively plotly figure that can be opened in any web browser, then saved with plotly's interactive GUI.

This pipeline also exports a pdf version of the same plot. However, the dimensions of this version are slightly different, and in my opinion looks worse.
I tried a few ways to fix this, but the simplest thing to do is just open the html file and use your web browser's print to pdf feature.
This should produce a full resolution, high quality pdf that is more aesthetically pleasing than the pdf version automatically saved by the pipeline

### Background ###

This is a pipeline for producing violin plots depicting the average expression across a provided set of genes per cell type.
This is essentially a re-creation of a feature available on the Broad Institue's Single Cell Portal, but that website limits the input list to 50 genes to conserve processing power.
This pipeline allows larger gene list inputs, and its programmatic nature will allow for integration into larger automated workflows, rather than requiring manual input online. 

The main input for this pipeline is a list of genes of interest.
This may be the result of a bulk RNA-seq experiment investigating differntial expression, alternative splicing, or any
other analysis that yields a list of genes. This should be stored as a csv with the list of genes in the first column.

This directory comes with single cell data from Kozareva et al., 2021: "A transcriptomic atlas of mouse cerebellar cortex comprehensively defines cell types"
Other datasets may be used, provided that they are downloaded and organized in the same manner as described below.

### Data ###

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

You can download any single cell data set from the Broad Institue's single-cell portal (making an account is required), or use the results of your own sequencing experiment.
In any case, you will need a data directory will the 4 files as named aboved

### Troubleshooting ###

The most likely cause of error is the input files not being formatted correctly.
Please ensure the following conditions are met:

    - Your gene list follows the formatting requirements outlined above
    - Your single-cell dataset holds gene IDs in the first column of genes.tsv
    - No data were corrupted while downloading single-cell dataset (check download logs)
    - All file paths are correct in your script

For some reason, I've been having some issues with launching my scripts via sbatch.
I recommend just running the pipeline directly on the command line
Will look into fixing this in the near future, hopefully.

I've never encountered this, but if you've made sure of all conditions above then the most likely problem is probably having a gene list with Ensembl IDs in the 1st column and Gene names in the second.
This pipeline will not work unless you have Gene names (i.e "MBNL") in the first column!
If you encounter any issues that you cannot resolve yourself, please feel free to email me at bdcarr@albany.edu


