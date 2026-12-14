Single cell expression pipeline

Ben Carr, Shorrock Lab

December 2026

### Background and Overview ###

This is a pipeline for visualizing the expression of a set of genes derived from a bulk RNA-seq experiment in a single-cell reference atlas. This allows us to understand in which cell types dysregulated genes are highly expressed, allowing for further studies to isolate these cells for mechanistic interpretation. I first developed this pipeline for the paper "Dysregulation of RNA splicing as a rescuable hallmark of disease vulnerability in sinocerebellar ataxia type 3" (Emerson and Carr, 2026, in review). In this paper, we identified a set of dysregulated skipped exon events through alternative splicing analysis with rMATS for several datasets, in both human and mouse models. The use of this pipeline allowed us to identify cell types in which these genes are highly expressed, allowing for further investigation into the cell-type specific mechanisms of SCA pathology.

Similar analyses can be easily performed with this pipeline. Currently, it comes ready with pre-built reference atlases for mouse and human cerebellum from the Allen Institute's Brain Cell Atlas (https://brain-map.org/bkp/explore/abc-atlas) with custom cell-type ontologies (see Lookup Tables below). Support for any given single-cell atlas in h5ad format is coming in a future version, as well as a nextflow pipeline that will allow this to be run on any machine (currently only the UAlbany HPCC is supported).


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

You should already have a genes of interest file produced from a bulk RNAseq analysis. This list can come from any source, such as an rMATS output, differential gene expression analysis, or manual selection. The only requirements are as follows:

    - File type: csv, tsv, txt, xlsx, xls, xlsm, xlsb
    - Must contain one gene NAME (not Ensembl ID) per row (i.e Mbnl1)
    - MUST contain a header row (if it does not, the first gene on your list will be removed)

Note that only the first column of your input file is used -- any information contained in all other columns will be thrown out. 
The pipeline is launched by calling scripts/bash/main.sh with the appropriate arguments outlined below.

For an example script, see the following command taken from Emerson_Carr_2026/make_plots.sh:

```
/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/bash/main.sh \
	--mode heatmap \
	--region cb \
	--input-file ./human_cerebellum/human_genes.csv \
	--output-dir ./human_cerebellum \
	--transform percent \
	--species human
```

### Arguments ###

The following arguments may be provided to main.sh:

```
--mode: Required, must be one of "heatmap" or "violin". Determines the type of plot to be made. Heatmaps plot each gene as a row and each cell type as a column -- the data shown in each box is the mean counts of that gene in that cell type, after the given transformation is applied. Violin plots provide a summary of the overall gene set's enrichment in each cell type.

--region: Deprecated -- currently only the cerebellar region is supported. Diencephalon support may be added at a later date.

--input-file: Required, this is the genes of interest file described above.

--output-dir: Default "." (current directory). Any path can be supplied to put results.

--transform: Default "raw". Possible options are:
    raw: Raw counts from the Allen Brain Cell atlas. Heatmaps display each gene's mean count across all cells of a given cell type. Violins display the distribution of every cell's mean count across all genes in the input list.
    log: Log1p function applied to all raw counts. Should yield the same conclusions as the raw values, but simply compresses the range for better visualization in the case of outliers
    normalized: Log2(CPM+1) counts from the Allen Brain Cell Atlas. Differs from the log transformation because standard scRNA-seq normalization procedure is applied, which includes depth based correction
    percent: Each genes mean raw count per cell type, divided by its total across all cell types. This allows us to compare the relative enrichment of genes on different orders of magnitude. This transformation is used for all heatmaps in the manuscript (only works for heatmaps).

--species: Default "mouse", must be one of "human" or "mouse". Describes the species of your samples of interest and the single cell atlas that will be used as reference.

--min-expression: Default 10, genes with less than this number of counts across all cells will be removed. This just helps guard against misaligned reads that add noise.

--cleanup: Default true, must be one of "true" or "false". If true, the expression matrices generated by this pipeline, which are often in the ballpark of ~20GB, are deleted to save disk space. 
Probably only ever needed for troubleshooting.

```
### Outputs ###

All results are written to the output directory, organized as follows:

```
output_dir/
├── logs/
│   └── {mode}_{region}_{transform}.log
├── results/
│   ├── output_report.txt
│   ├── unprocessed_input.csv
│   ├── removed_by_expression_filter.txt
│   ├── subclass_breakdown.csv
│   ├── excluded_subclasses_report.csv
│   └── heatmap_data_{transform}.csv  OR  violin_data_{transform}.csv
├── figures/
│   └── heatmap_{transform}.pdf  OR  violin_{transform}.html
└── data/
    ├── input_genes.csv
    ├── metadata.csv
    ├── cells_raw_subset.csv
    ├── expression_matrix_raw_subset.csv   (deleted when --cleanup is true)
    └── expression_matrix_log2_subset.csv  (normalized only, deleted when --cleanup is true)
```

logs/: The SLURM log for the run, useful for troubleshooting.

results/output_report.txt: A summary of how your gene list was filtered before plotting: the number of genes originally in your input, the number of duplicates removed (rMATS outputs will often include duplicate genes because there can be several distinct splicing events in a single gene), the number of genes not found in the atlas, and the number used for the analysis. I recommend providing these numbers in the methods of any analysis using this pipeline. 

results/unprocessed_input.csv: Your gene list before any filtering. Use this to check that your input file was parsed correctly (e.g. that your header row was dropped and not your first gene).

results/removed_by_expression_filter.txt: Genes removed because they had fewer total counts across all cells than --min-expression (default 10). These are mostly genes with functionally zero expression such as lncRNAs.

results/subclass_breakdown.csv: Every Allen cell type (subclass for mouse, cluster for human) present in the region, with its cell count and percent of all cells.

results/excluded_subclasses_report.csv: The Allen cell types that were not assigned one of our labels (see Lookup Tables below) and were therefore left out of the plots, with cell counts, percentages, and a total.

results/heatmap_data_{transform}.csv / violin_data_{transform}.csv: The dataframe of values plotted. For heatmaps this is a gene x cell type matrix; for violins it is one row per cell with its mean expression across your gene list and its cell type. This can be used to report exact values of genes of interest, since the heatmap does not list gene names and the violin plot summarizes across the whole input list. 

figures/: The heatmap is saved directly as a PDF. The violin plot is saved as an interactive plotly HTML file, which can be opened in any web browser. The violin_{transform}_files/ folder next to it must stay in the same directory or the HTML file will not render. Note that the violin plot is not saved as a PDF -- for publication, open the HTML file in a web browser and use the "print to PDF" feature. Attempts to save the violin plot as a PDF automatically were abandoned because it never looked exactly the same as the HTML version. 

data/: All the processed data used for plotting. The expression matrices are quite large, so they are deleted after the run unless --cleanup false is given.

### Data ###

The following single-cell atlases were used for this publication, both accessed from the Allen Brain Cell Atlas:

Mouse: Whole mouse brain 10X dataset (WMB-10X)
Yao, Z., van Velthoven, C.T.J., Kunst, M. et al. A high-resolution transcriptomic and spatial atlas of cell types in the whole mouse brain. Nature 624, 317–332 (2023). https://doi.org/10.1038/s41586-023-06812-z

Human: Whole human brain 10X v3 dataset (WHB-10Xv3)
Siletti, K., Hodge, R., Mossi Albiach, A. et al. Transcriptomic diversity of cell types across the adult human brain. Science 382, eadd7046 (2023). https://doi.org/10.1126/science.add7046

Cell type labels were adapted from:
Kozareva, V., Martin, C., Osorno, T. et al. A transcriptomic atlas of mouse cerebellar cortex comprehensively defines cell types. Nature 598, 214–219 (2021). https://doi.org/10.1038/s41586-021-03220-z
More details on these labels are provided below.

The atlases are downloaded automatically with the Allen Institute's abc_atlas_access package the first time the pipeline is run, and cached in data/abc_atlas. Note that the first run will take considerably longer while the data downloads.

### Lookup Tables ###

Previous work in our lab (Soto, Isabel et al. “Cardiovascular Exercise Drives Neuroprotection in a Mouse Model of Spinocerebellar Ataxia 1 Via Rescue of Aberrant Splicing.” Annals of neurology vol. 100,4 (2026): 850-866. doi:10.1002/ana.78282) used the Kozareva et al. (2021) atlas described above. We have since transitioned to using the Allen Brain Cell atlas for several reasons, including the availability of additional species, brain regions, and cell types. However, the ABC atlas uses its own cell type taxonomy, which is designed for the whole brain and does not match the cell type names commonly used in cerebellar research. To keep our figures consistent with previous work, every Allen cell type is translated to a label from Kozareva et al., using a lookup table in lookup_tables/. Any cell whose Allen type does not appear in the lookup table is excluded from the plots and reported in results/excluded_subclasses_report.csv.

Mouse (lookup_tables/cerebellum_subclass_lookup_mouse.csv):
This table was built by mapping the cells from the Kozareva atlas onto the Allen whole mouse brain taxonomy with the Allen Institute's MapMyCells tool (cell_type_mapper). Each Kozareva label was then assigned the Allen subclass that the majority of its cells mapped to. The mapping tool reported high confidence in all of these cell type equivalences: for 16 of the 18 Kozareva labels, over 96% of cells mapped to the same Allen subclass. The two exceptions were Golgi (86.2%) and OPC (76.2%). The full summary is in lookup_tables/build/kozareva_vs_allen_summary_cerebellum.csv.

Two Allen DCN subclasses (295 CBN Dmbx1 Gaba and 250 CBN Neurod2 Pvalb Glut) were added by hand, both labeled "DCN". We were particularly interested in these cell types because prior research has indicated them as potential drivers of SCA pathology.

The mapping can be re-run by calling sbatch cerebellum.sh from lookup_tables/build/. This requires the Kozareva h5ad and metadata.tsv files in data/kozareva/.

Human (lookup_tables/cerebellum_human_cluster_lookup.csv):
The human atlas only identifies cell types by uninformative cluster names (e.g. "Astro_52"), so the mouse approach could not be reused. Instead, I used the cluster annotation table published by the atlas authors (https://github.com/linnarsson-lab/adult-human-brain/blob/main/tables/cluster_annotation.xlsx) and matched each cluster to a Kozareva label by name to manually build a lookup table.

There are three differences from the mouse table:

    - Purkinje cells are excluded because only 11 Purkinje cells exist in the human cerebellum data, which is too few for a reliable expression estimate.
    - There are no DCN cells in the human data.
    - COP (Committed Oligodendrocyte Precursor) cells are included, since they are annotated in the human atlas but not in mouse.

The full reasoning, including cell counts for every label, is in lookup_tables/build/human_cell_type_mapping.Rmd.

Diencephalon (lookup_tables/diencephalon_subclass_lookup_mouse.csv):
Although there exists a lookup table for the diencephalon, it is currently a placeholder -- every cell type maps to itself. We were unable to annotate the diencephalon regions in a way that matched our dissection and was biologically meaningful. Further work may revisit this topic.

### TODO ###
Future versions will include support for any arbitrary reference atlas in h5ad format. I also plan to port this to nextflow to allow for better sharability and user-friendliness.

### AI Disclosure ###

The vast majority of code and documentation in this repo was written by hand. AI was used in a limited capacity for debugging and connecting scripts together, all of which were reviewed manually. AI was used to write all unit tests after working out the math by hand. 
