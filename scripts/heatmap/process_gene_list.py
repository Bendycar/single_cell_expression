#!/usr/bin/env python
from collections import Counter
from pathlib import Path
import pandas as pd
import argparse
from abc_atlas_access.abc_atlas_cache.abc_project_cache import AbcProjectCache
from abc_atlas_access.abc_atlas_cache.anndata_utils import get_gene_data

# Modified version of process_gene_list.py designed to iterate through a directory containing only gene list csvs
# Processes each list independently and creates separate output directories for each one

abc_cache_path = f"/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/abc_atlas" # Hardcoding for now, but should be a command line input eventually

def count_duplicates(genes_of_interest):
    """
    Input:
        - genes_of_interest: List containing all genes to be analyzed
    Output:
        - initial_genes: Int, number of genes in initial list
        - number_dupes: Int, difference between initial_genes and the number of unique genes. Note that this is the number of duplicate copies, NOT the number of genes that are duplicated.
        - duplicated_genes: Dict, mapping of each duplicated gene to its number of appearances.

    This function does NOT modify the initial list. Instead, it only counts the number and identity of duplicate genes.
    De-duplication itself is performed later in write_final_gene_list() by casting genes_of_interest to a set.
    """

    initial_genes = len(genes_of_interest)
    unique_genes = len(set(genes_of_interest))
    number_dupes = initial_genes - unique_genes

    ## Getting breakdown of how many duplications for each duplicate gene
    gene_counts = Counter(genes_of_interest)
    duplicated_genes = {gene: count for gene, count in gene_counts.items() if count > 1}

    return initial_genes, number_dupes, duplicated_genes


def print_filtering_warnings(not_found, number_dupes, genes_of_interest):
    """
    Input:
        - not_found: List, genes not found in single-cell dataset. Comes from check_not_found() function.
        - number_dupes: Int, number of duplicate gene copies found. Comes from count_duplicates() function.
        - genes_of_interest: List, the original (still containing duplicates and missing genes) input gene list. Used to compute the count of genes remaining after filtering.
    Output:
        None, prints message to terminal to give the user a heads up and indicate that they should maybe look at the output_report.txt file

    This function should do nothing if there are no duplicate genes and no genes not found in the single-cell atlas.
    However, if either of those conditions are met, this function will print a warning to the user indicating this.
    Worth noting that de-duplication happens before checking if genes exist in the single-cell atlas
    Therefore the number of genes not found in single cell dataset represents the number of unique genes not found
    This could lead to confusion if someone uploads there original, non-de-duplicated set to the single cell portal, where it might appear that more genes were not found online
    """

    genes_remaining = len(genes_of_interest) - len(not_found) - number_dupes
    if number_dupes > 0:
        print(
            f"Warning: {number_dupes} genes were found to appear multiple times, and were removed from the final data set"
        )
        print(f"{genes_remaining} genes remain\n")
        print("See output report for detailed breakdown")

    if not_found:
        print(
            f"Warning: {len(not_found)} genes from gene list provided were not found in the single cell dataset"
        )
        print("See output report for list of genes removed from list for analysis")


def check_not_found(genes, genes_of_interest):
    """
    Input:
        - genes: List, full set of genes from the single-cell atlas. Comes from load_genes_of_interest().
        - genes_of_interest: List, genes for analysis. Comes from load_genes_of_interest(); deduplicated within this function for the lookup.

    Output:
        - not_found: List, genes from genes_of_interest that are not present in the single-cell atlas. Used for the output report and downstream filtering.

    Matching is case-insensitive: the atlas gene list is lowercased into a lookup dict, and genes_of_interest is already lowercased upstream in load_genes_of_interest().
    """
    not_found = []
    genes_of_interest = list(set(genes_of_interest))

    gene_set = {
        gene.lower() for gene in genes
    }  # All genes are made lowercase to ensure case insensitive search
    for gene in genes_of_interest:
        if gene.lower() in gene_set:
           continue 
        else:
            not_found.append(gene)


    return not_found


def load_genes_of_interest(genes_of_interest_path, output_dir):
    """
    Input:
        - genes_of_interest_path: Str, file path to genes of interest. Must have genes in the first column, with a header. Accepted file types: xlsx, xls, xlsm, xlsb, txt, tsv, csv
        - output_dir: Str, path to output directory. A copy of the parsed input gene list is written here as initial_input.csv for validation.

    Output:
        - genes_of_interest: List, parsed genes of interest, lowercased and stripped of surrounding whitespace/quotes.
    """

    extension = str(genes_of_interest_path).split(".")[-1].lower()
    if extension in ["xlsx", "xls", "xlsm", "xlsb"]:
        genes_of_interest = pd.read_excel(genes_of_interest_path)
        genes_of_interest = genes_of_interest.iloc[:, 0].tolist()
    elif extension == "txt":
        with open(genes_of_interest_path, "r") as fh:
            lines = [line.strip() for line in fh if line.strip()]
            genes_of_interest = lines[
                1:
            ]  # Skipping the header line, the read_csv function does this automatically for the other file types
    elif extension == "tsv":
        genes_of_interest = pd.read_csv(genes_of_interest_path, sep="\t")
        genes_of_interest = genes_of_interest.iloc[:, 0].tolist()
    elif extension == "csv":
        genes_of_interest = pd.read_csv(genes_of_interest_path)
        genes_of_interest = genes_of_interest.iloc[:, 0].tolist()
    else:
        raise Exception(
            "Input file must have one of the following extensions: xlsx, xls, xlsm, xlsb, txt, tsv, csv"
        )

    genes_of_interest = [
        str(gene).strip().strip("\"'") for gene in genes_of_interest
    ]  # No longer making lowercase at this step, will only do this for check_not_found

    output_file = f"{output_dir}/results/unprocessed_input.csv"
    with open(output_file, "w") as fh:
        for gene in genes_of_interest:
            fh.write(f"{gene}\n")

    return genes_of_interest

def load_atlas_genes(abc_cache_path, species):
    """
    Input:
        - abc_cache_path: Str, path to the local ABC Atlas cache directory.
        - species: Str, "mouse" or "human"; selects which atlas directory the gene table is pulled from.

    Output:
        - genes: List, full atlas gene symbol list read from the ABC Atlas gene metadata at runtime.

    Replaces the previous static genes.csv (--all_genes) input: the full atlas gene list is now read directly
    from the cache each run, so there is no separate gene file to keep in sync with the atlas.
    """
    download_base = Path(abc_cache_path)
    abc_cache = AbcProjectCache.from_cache_dir(download_base)
    if species == "mouse":
        directory = "WMB-10X"
    elif species == "human":
        directory = "WHB-10Xv3" # Need to check this
    else:
        raise Exception("Species must be one of 'human' or 'mouse'")

    gene = abc_cache.get_metadata_dataframe(directory=directory, file_name="gene")
    return gene["gene_symbol"].tolist() # Gene symbols matched case-insensitively against genes of interest in check_not_found

def write_output_report(
    initial_genes,
    number_dupes,
    not_found,
    cleaned_genes,
    duplicated_genes,
    output_file,
):
    """
    Input:
        - initial_genes: Int, starting number of genes
        - number_dupes: Int, number of duplicate gene copies removed. Note this is NOT the number of genes with duplicates. I.e. if Gene A has 2 copies and Gene B has 3 copies, number_dupes will be 3.
        - not_found: List, genes not found in single-cell atlas. The length is reported in the output.
        - cleaned_genes: Iterable (set), final set of genes passing all filters. Only used to count the number of genes passing all filters.
        - duplicated_genes: Dict, genes with duplication events and their counts. Length of this dictionary would give you the number of genes that are duplicated, if this is desired.
        - output_file: Str, path the output report will be written to
    Output:
        Writes file with the above information

    This function gives an output report breaking down how many genes were left for analysis after de-duplication and checking against the single-cell gene list
    This information should probably (definitely?) be included while publishing figures
    """
    with open(output_file, "w") as fh:
        fh.write(f"Number of genes in initial list: {initial_genes}\n")
        fh.write(f"Number of duplicated genes removed: {number_dupes}\n")
        fh.write(f"Number of genes not found in single cell atlas: {len(not_found)}\n")
        fh.write(f"Total genes used for analysis: {len(cleaned_genes)}\n")
        fh.write("\n")
        fh.write("Duplicated genes:\n")
        for gene, count in sorted(duplicated_genes.items()):
            fh.write(f"{gene}: {count} appearances\n")
        fh.write("\n")
        fh.write(f"Genes not found in single cell database:\n")
        for gene in not_found:
            fh.write(f"    - {gene}\n")

def write_final_gene_list(genes_of_interest, not_found, output_dir):
    """
    Input:
        - genes_of_interest: List, parsed input gene list (may contain duplicates and atlas-missing genes).
        - not_found: List, genes absent from the single-cell atlas. Comes from check_not_found().
        - output_dir: Str, directory where input_genes.csv will be written.
    Output:
        - cleaned_genes: Set, deduplicated genes that are also present in the atlas. Also written to {output_dir}/input_genes.csv for downstream consumption by plot_violins.R.
    """
    cleaned_genes = set(genes_of_interest) - set(not_found) # Casting to set will remove duplicates, and subtracting sets will remove genes not found
    with open(f"{output_dir}/data/input_genes.csv", "w") as fh:
        for gene in cleaned_genes:
            fh.write(f"{gene}\n")

    return cleaned_genes

def subset_matrix(cleaned_genes, abc_cache_path, region, species):
    download_base = Path(abc_cache_path)
    abc_cache = AbcProjectCache.from_cache_dir(download_base)
    if species == "mouse":
        directory = "WMB-10X"
        roi = "region_of_interest_acronym"
    elif species == "human":
        directory = "WHB-10Xv3" # Need to check this
        roi = "anatomical_division_label" # They also have a region_of_interest_label column, but this seems to be the right level of specificity
    else:
        raise Exception("Species must be one of 'human' or 'mouse'")
   
    cell = abc_cache.get_metadata_dataframe(directory=directory, file_name="cell_metadata")
    cell.set_index("cell_label", inplace=True)
    
    matrices = cell.groupby(["dataset_label", "feature_matrix_label"])[
        ["library_label"]
    ].count()
    matrices.columns = ["cell_count"]
    
    gene = abc_cache.get_metadata_dataframe(directory=directory, file_name="gene")
    # gene.set_index("gene_symbol")
    
    
    print(f"Manifest:\n {abc_cache.current_manifest}")
    print(f"Cells:\n {cell.head()}")
    print(f"Number of Cells:\n {len(cell)}")
    print(f"Genes:\n {gene.head()}")
    print(f"Number of Genes:\n {len(gene)}")
    print(f"Matrices:\n {matrices}")
    print(f"Matrix indices:\n {matrices.index}")
    print(f"Cell columns: {cell.columns}")
    
    if region == "dien":
        regions = ["HY", "LSX", "MB", "P", "PAL", "sAMY", "STRd", "STRv", "TH"] 
    elif region == "cb":
        if species == "mouse":
            regions = ["CB"]
        else:
            regions = ["Cerebellum"]
    else:
        raise Exception("Region must be one of 'cb' or 'dien' (cerebellum or diencephalon)")

    cells_subset = cell[cell[roi].isin(regions)]
    gene_names = list(cleaned_genes) # Selecting only genes we care about for this run 
    
    # Below lines taken from: https://alleninstitute.github.io/abc_atlas_access/notebooks/general_accessing_10x_snRNASeq_tutorial.html
    region_gene_data = get_gene_data(
        abc_atlas_cache=abc_cache,
        all_cells=cells_subset,
        all_genes=gene,
        selected_genes=gene_names,
        data_type = "raw", # We have decided we want raw counts for this analysis
        chunk_size = 1024
    )
    region_gene_data = region_gene_data[pd.notna(region_gene_data[region_gene_data.columns[0]])]
    region_gene_data = region_gene_data.groupby(region_gene_data.columns, axis=1).sum() #Allen database has multiple ensembl IDs mapping to single gene name -- this collapses them
    
    
    cells_subset.to_csv("./data/cells_raw_subset.csv") # Not writing yet because we need to add metadata
    region_gene_data.to_csv("./data/expression_matrix_raw_subset.csv")
    #gene.to_csv("./genes.csv", index = False) # I think this was left from when the Rscript needed the full genes file, but shouldn't need this now

    return cells_subset

def add_metadata(cells_csv, abc_cache_path, species):

    if species == "human":
        # Human metadata is gene-independent: the region's cells keyed by cluster_alias.
        # cluster_alias is already in the base cell_metadata (written to cells_raw_subset.csv by
        # subset_matrix), and the human taxonomy is resolved downstream in R via the cluster lookup,
        # so we do NOT use the mouse-only cell_metadata_with_cluster_annotation view.
        cells = pd.read_csv("./data/cells_raw_subset.csv")
        cells[["cell_label", "cluster_alias", "anatomical_division_label"]].to_csv("./data/metadata.csv", index=False)
        return

    download_base = Path(abc_cache_path)
    abc_cache = AbcProjectCache.from_cache_dir(download_base)
    if species == "mouse":
        directory = "WMB-10X"
    elif species == "human":
        directory = "WHB-10Xv3" # Need to check this
    else:
        raise Exception("Species must be one of 'human' or 'mouse'")

    cell = abc_cache.get_metadata_dataframe(
        directory=directory, file_name="cell_metadata_with_cluster_annotation"
    )
    # cell.set_index("cell_label", inplace=True)
    
    diencephalon_cells = pd.read_csv(f"./data/cells_raw_subset.csv") # In the near future I should modify this to just use the data stored in memory, rather than loading a new csv
    cells_with_metadata = pd.merge(diencephalon_cells, cell)
    
    print(f"All cells count: {len(cell)}")
    print(f"Diencephalon cells count: {len(diencephalon_cells)}")
    print(f"Merged cells count: {len(cells_with_metadata)}")
    
    
    columns_of_interest = ["cell_label", "brain_section_label", "region_of_interest_acronym", "dataset_label", "cluster_alias", "neurotransmitter", "class", "subclass", "supertype", "cluster"]
    
    metadata_subset = cells_with_metadata[columns_of_interest]
    
    metadata_subset.to_csv("./data/metadata.csv", index = False)

def TODO_fix_lateradd_metadata(cells, abc_cache_path):
    # This doesn't need region because it loads all metadata then merges on the cells found in subset matrix

    download_base = Path(abc_cache_path)
    abc_cache = AbcProjectCache.from_cache_dir(download_base)
    
    meta = abc_cache.get_metadata_dataframe(
        directory="WMB-10X", file_name="cell_metadata_with_cluster_annotation"
    )
    # cell.set_index("cell_label", inplace=True)
    
    cells_with_metadata = pd.merge(cells.reset_index(), meta, on = "cell_label") # Resetting index because merge needs to be on columns
    
    columns_of_interest = ["cell_label", "brain_section_label", "region_of_interest_acronym", "dataset_label", "cluster_alias", "neurotransmitter", "class", "subclass", "supertype", "cluster"]
    
    metadata = cells_with_metadata[columns_of_interest]
    
    metadata.to_csv("./data/metadata.csv", index = False)

def download_taxonomy(abc_cache_path, species):
    """
    Input:
        - abc_cache_path: Str, path to the local ABC Atlas cache directory.
        - species: Str, "mouse" or "human"

    Output:
        Just downloads the species-appropriate cluster taxonomy metadata to the local ABC Atlas cache.

    Replaces download_tutorial.py, which I wanted to eliminate so people don't have to separately run these before the pipeline is setup
    """
    download_base = Path(abc_cache_path)
    abc_cache = AbcProjectCache.from_cache_dir(download_base)
    if species == "mouse":
        directory = "WMB-taxonomy"
    elif species == "human":
        directory = "WHB-taxonomy"
    else:
        raise Exception("Species must be one of 'human' or 'mouse'")

    abc_cache.get_directory_metadata(directory)

def get_args():
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-a",
        "--all_genes",
        help="Deprecated and ignored. The full atlas gene list is now loaded at runtime from the ABC Atlas cache. Kept only so existing wrapper scripts that still pass this flag do not error.",
        type=str,
        required=False,
    )
    parser.add_argument(
        "-g",
        "--gene_list",
        help="Directory of gene files, containing genes of interest in the first column. Accepted file types: xlsx, xls, xlsm, xlsb, txt, tsv, csv",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-o",
        "--output_dir",
        help="Where you would like your output files to go",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-r",
        "--region",
        help="Brain region you are querying -- cerebellum or diencephalon",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-s",
        "--species",
        help="Species of input data -- human or mouse",
        type=str,
        required=False,
        default = "mouse" # Making mouse default just so I don't destroy all previous scripts
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()
    genes_of_interest_path = args.gene_list
    output_dir = args.output_dir
    region = args.region
    species = args.species

    # Step 0: Download the taxonomy metadata
    # This was previously down in some standalone download script (download_tutorial.py)
    # Adding it to this script so those initial download scripts don't need to be run
    download_taxonomy(abc_cache_path, species)

    # Step 1: Parse the input gene list. Also writes initial_input.csv to output_dir for validation.
    genes_of_interest = load_genes_of_interest(
        genes_of_interest_path, output_dir
    )

    # Step 1b: Load the full atlas gene list at runtime from the ABC Atlas cache (replaces the old genes.csv / --all_genes input).
    all_genes = load_atlas_genes(abc_cache_path, species)

    # Step 2: Count duplicate gene copies for reporting. Deduplication itself happens later in write_final_gene_list().
    initial_genes, number_dupes, duplicated_genes = count_duplicates(genes_of_interest)

    # Step 3: Identify genes that don't exist in the single-cell atlas.
    not_found = check_not_found(all_genes, genes_of_interest)

    # Step 4: Print a heads-up to stdout if anything was filtered. Detailed info goes to the output report.
    print_filtering_warnings(not_found, number_dupes, genes_of_interest)

    # Step 5: Build the final cleaned gene list (deduped + atlas-present) and write it to {output_dir}/gene_input.csv for the R script.
    cleaned_genes = write_final_gene_list(genes_of_interest, not_found, output_dir)

    # Step 6: Write the pretty output report.
    write_output_report(
        initial_genes,
        number_dupes,
        not_found,
        cleaned_genes,
        duplicated_genes,
        output_file=f"{output_dir}/results/output_report.txt",
    )

    # Step 7: New in this version, we process the Allen Brain Cell Atlas at runtime to produce an expression matrix that contains only genes of interest
    # This way, the Rscript only has to load the genes we care about, rather than the whole massive diencephalon database
    cells = subset_matrix(cleaned_genes, abc_cache_path, region, species)

    # Step 8: Also using ABC Atlas to add metadata information to cells.csv, producing a new metadata.csv
    add_metadata(cells, abc_cache_path, species)
