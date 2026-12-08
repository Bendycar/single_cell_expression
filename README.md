Gene expression violin plot pipeline
Ben Carr, Shorrock Lab
December 2025

### Background and Overview ###

This is a pipeline for visualizing the expression of a set of genes derived from a bulk RNA-seq experiment in a single-cell reference atlas. This allows us to understand in which cell types dysregulated genes are highly expressed, allowing for further studies to isolate these cells for mechanistic interpretation. I first developed this pipeline for the paper "Dysregulation of RNA splicing as a rescuable hallmark of disease vulnerability in sinocerebellar ataxia type 3" (Emerson and Carr, 2026, in review). In this paper, we identified a set of dysregulated skipped exon events through alternative splicing analysis with rMATS for several datasets, in both human and mouse models. The use of this pipeline allowed us to identify cell types in which these genes are highly expressed, allowing for further investigation into the cell-type specific mechanisms of SCA pathology.

Similar analyses can be easily performed with this pipeline. Currently, it comes ready with pre-built reference atlases for mouse and human cerebellum from the Allen Institute's Brain Cell Atlas (https://brain-map.org/bkp/explore/abc-atlas) with custom cell-type ontologies (see Lookup Tables below). Support for any given single-cell atlas in h5ad format is coming in a future version. 


### Getting Started ###
You will need conda / mamba installed. 
Clone the repo, then create and activate the conda environment for this pipeline:

```
git clone https://github.com/Bendycar/single_cell_expression/
cd single_cell_expression
conda env create -f env.yaml
conda activate single_cell_expression
```

### Usage ###

You should already have a genes of interest file produced from a bulk RNAseq analysis. This list can come from any source, such as an rMATS output, differential gene expression analysis, or manual selection. The only requires are as follows:

    - File type: csv, tsv, txt, xlsx, xls, xlsm, xlsb
    - Must contain one gene NAME (not Ensembl ID) per row (i.e Mbnl1)
    - MUST contain a header row (if it does not, the first gene on your list will be removed)

Note that only the first column of your input file is used -- any information contained in all other columns will be thrown out. 
The pipeline is launched by calling scripts/bash/main.sh with the appropriate arguments outlined below.

### Arguments ###

The following arguments may be provided to main.sh:

```
--mode: Required, must be one of "heatmap" or "violin". Determines the type of plot to be made. Heatmaps plot each gene as a row and each cell type as a column -- the data shown in each box is the counts of that gene in that cell type, after the given transformation is applied. Violin plots provide a summary of the overall gene set's enrichment in each cell type.

--region: Deprecated -- currently only the cerebellar region is supported. Diencephalon support may be added at a later date.

--input-file: Required, this is the genes of interest file described above.

--output-dir: Default "." (current directory). Any path can be supplied to put results.

--transform: Default "raw". Possible options are:
    raw: Raw counts from the Allen Brain Cell atlas. Heatmaps display each gene's mean count across all cells of a given cell type. Violins display the distribution of every cell's mean count across all genes in the input list.
    log: Log1p function applied to all raw counts. Should yield the same conclusions as the raw values, but simply compresses the range for better visualization in the case of outliers
    normalized: Log2(CPM+1) counts from the Allen Brain Cell Atlas. Differs from the log transformation because standard scRNA-seq normalization procedure is applied, which includes depth based correction
    percent: Raw counts across normalized gene-wise to add up to 100% across cell types. This allows us to compare the relative enrichment of genes on different orders of magnitude. This transformation is used for all heatmaps in the manuscript.
```

### Outputs ###

Describe each output in detail
Note on exporting pdfs by hand

### Data ###

The following single-cell atlases were used for this publication:

Cite mouse
Cite human

### Lookup Tables ###

Detailed explanation of how tables were constructed



