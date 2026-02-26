#!/usr/bin/env python
from collections import Counter
import scipy.io as sio
import scanpy as sc
import pandas as pd
import argparse


def count_duplicates(genes_of_interest):
    """
    Input:
        - genes_of_interest: List containing all genes to be analyzed
    Output:
        - initial_genes: Int, number of genes in initial list
        - unique_genes: Int, number of unnique genes
        - number_dupes: Int, difference between initial_genes and unique_genes. Note that this is the number of duplicate copies, NOT the number of genes that are duplicated.

    This function does NOT modify the initial list. Instead, it only counts the number and identity of duplicate genes.
    De-duplication is achieved by simply casting the genes_of_interest list to a set in the subset_matrix function
    """

    initial_genes = len(genes_of_interest)
    unique_genes = len(set(genes_of_interest))
    number_dupes = initial_genes - unique_genes

    ## Getting breakdown of how many duplications for each duplicate gene
    gene_counts = Counter(genes_of_interest)
    duplicated_genes = {gene: count for gene, count in gene_counts.items() if count > 1}

    return initial_genes, number_dupes, duplicated_genes


def print_filtering_warnings(not_found, number_dupes, gene_indices):
    """
    Input:
        - not_found: List, genes not found in single-cell dataset. Comes from subset_matrix() function.
        - number_dupes: Int, number of duplicate genes found. Comes from count_duplicates() function.
        - gene_indices: Indices in single-cell genes list where genes that pass all filters are found. Just used to determine number of genes remaining.
    Output:
        None, prints message to terminal to give the user a heads up and indicate that they should maybe look at the output_report.txt file

    This function should do nothing if there are no duplicate genes and no genes not found in the single-cell atlas.
    However, if either of those conditions are met, this function will print a warning to the user indicating this.
    Worth noting that de-duplication happens before checking if genes exist in the single-cell atlas
    Therefore the number of genes not found in single cell dataset represents the number of unique genes not found
    This could lead to confusion if someone uploads there original, non-de-duplicated set to the single cell portal, where it might appear that more genes were not found online
    """
    if number_dupes > 0:
        print(
            f"Warning: {number_dupes} genes were found to appear multiple times, and were removed from the final data set"
        )
        print(f"{len(gene_indices)} genes remain\n")
        print("See output report for detailed breakdown")

    if not_found:
        print(
            f"Warning: {len(not_found)} genes from gene list provided were not found in the single cell dataset"
        )
        print("See output report for list of genes removed from list for analysis")


def subset_matrix(genes, matrix, genes_of_interest):
    """
    Input:
        - genes: List, of genes in entire single-cell dataset. Comes from load_single_cell() function.
        - matrix: Expression matrix from single-cell dataset. Comes from load_single_cell() function.
        - genes_of_interest: List, of genes for analysis. Comes from load_single_cell() function. Should be raw input to begin with, then is deduplicated within this function.

    Output:
        - gene_indices: List, of indices in the genes list where our genes of interest are found. Note that this contains only genes passing the de-duplication filter and are found in the single-cell dataset
        - not_found: List, genes that are not found in the single-cell dataset. Used for output report.
        - matrix_subset: Subset of expression matrix that only contains genes of interest.

    This function is the main purpose of this script.
    The single-cell expression matrix is a massive dataframe where rows are genes and columns are single cells.
    Crucially, genes are listed in the same order in this matrix as in genes.tsv.
    Therefore, it is possible to search through genes.tsv for our genes of interest, and extract just a list of indices corresponding to these genes.
    When we slice the matrix to contain only these rows, this leaves us with an expression matrix containing only our genes of interest.
    This subsetted expression matrix is used as input for the plot_violins.R script later.
    """
    gene_indices = []
    not_found = []
    genes_of_interest = list(set(genes_of_interest))

    gene_set = {
        g.lower(): i for i, g in enumerate(genes)
    }  # All genes are made lowercase to ensure case insensitive search
    for gene in genes_of_interest:
        if gene in gene_set:
            gene_indices.append(gene_set[gene])
        else:
            not_found.append(gene)

    matrix_subset = matrix[gene_indices, :]

    return gene_indices, not_found, matrix_subset


def load_genes_of_interest(genes_of_interest_path, output_dir):
    """
    Input:
        - genes_of_interest: Str, file path to genes of interest csv. Must have genes in the first column, with a header. Command line argument. Accepted file types: xlsx, xls, xlsm, xlsb, txt, tsv, csv
        - output_dir: Str, path to output directory. Used to output genes of interest for validation.

    Output:
        - genes_of_interest: List, all genes we are interested in subsetting that were provided in the input csv

    This function loads our genes of interest, and writes a file containing just this list for validation.
    """

    extension = genes_of_interest_path.split(".")[-1].lower()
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

    output_file = f"{output_dir}/initial_input.csv"
    with open(output_file, "w") as fh:
        for gene in genes_of_interest:
            fh.write(f"{gene}\n")

    genes_of_interest = [
        str(gene).lower().strip().strip("\"'") for gene in genes_of_interest
    ]  # Making all lowercase for purposes of matching against single cell dataset, removing quotes and spaces
    # Could maybe do this later? People would probably prefer output information to be in the case they submit
    # TODO: Or just create a lowercase copy for matching and report the upper case genes in the output report

    return genes_of_interest


def load_single_cell(data_dir: str, normalize=False):
    """
    Input:
        - data_dir: Str, path to directory containing single-cell expression data. Must include only "matrix.mtx" and "genes.tsv" for this function, and "metadata.tsv" and "barcodes.tsv" for the R script.
        - normalize: Bool, default to false. If true, performs library size and natural log normalization on raw counts matrix.
            After discussions with Hannah, we have decided that we should not invoke this option because absolute differences in expression levels between cell types are biologically meaningful

    Output:
        - matrix: Single-cell expression matrix, used as input for subset
        - genes: List, all genes included in single-cell study

    This function opens the single-cell data directory to load the expression matrix and list of genes
    """

    matrix = sio.mmread(f"{data_dir}/matrix.mtx").tocsr()  # type: ignore
    # The .tocsr() method is needed in order for the slicing operation later on in the subset_matrix function (matrix_subset = matrix[gene_indices, :]) to work

    if normalize:  # Applies library size and natural log normalization
        anndata_temp = sc.AnnData(
            X=matrix.T
        )  # Need to transpose .mtx file to be in the scanpy format (observations x genes)
        sc.pp.normalize_total(
            anndata_temp,
            target_sum = 1e4
        )  
        sc.pp.log1p(anndata_temp)  # Natural log by default
        matrix = (
            anndata_temp.X.T.tocsr()
        )  # Transpose back to 10X format (genes x observations), also need csr again

    genes = pd.read_csv(f"{data_dir}/genes.tsv", header=None)[
        0
    ].tolist()  # Captures list of genes in the first column
    # This should work with no problem because the format of gene lists from a single-cell sequencing run should be standardized
    # TODO: Add a note in the troubleshooting section of README that they will need to reorganize the genes.tsv file if this assumption is violated (common case might be Ensembl IDs in 1st column, genes in 2nd)
    return matrix, genes


def write_output_report(
    initial_genes,
    number_dupes,
    not_found,
    gene_indices,
    duplicated_genes,
    output_file="output_report.txt",
):
    """
    Input:
        - initial_genes: Int, starting number of genes
        - number_dupes: Int, number of duplicate genes removed. Note this is NOT the number of genes with duplicates. I.e if Gene A has 2 copies and gene B has 3 copies, number_dupes will be 3.
        - not_found: Int, number of genes not found in single-cell atlas
        - gene_indices: List, positions of genes of interest in single-cell genes.tsv. Only used to count the number of genes passing all filters.
        - duplicated_genes: Dict, genes with duplication events and their counts. Length of this dictionary would give you the number of genes that are duplicated, if this is desired.
        - output_file: Str, what the output report will be written to
    Output:
        Writes file with the above information

    This function gives an output report breaking down how many genes were left for analysis after de-duplication and checking against the single-cell gene list
    This information should probably (definitely?) be included while publishing figures
    """
    with open(output_file, "w") as fh:
        fh.write(f"Number of genes in initial list: {initial_genes}\n")
        fh.write(f"Number of duplicated genes removed: {number_dupes}\n")
        fh.write(f"Number of genes not found in single cell atlas: {len(not_found)}\n")
        fh.write(f"Total genes used for analysis: {len(gene_indices)}\n")
        fh.write("\n")
        fh.write("Duplicated genes:\n")
        for gene, count in sorted(duplicated_genes.items()):
            fh.write(f"{gene}: {count} appearances\n")
        fh.write("\n")
        fh.write(f"Genes not found in single cell database:\n")
        for gene in not_found:
            fh.write(f"    - {gene}\n")


def write_output_files(output_dir, matrix_subset, gene_indices, genes):
    """
    Input:
        - output_dir: Str, path to output directory. Command line argument
        - matrix_subset: Subsetted matrix, written as matrix.mtx to be read in by R script.
        - gene_indices: List, positions of genes of interest in single-cell genes.tsv
        - genes: List, copy of genes.tsv
    Output:
        Writes matrix.mtx and genes.tsv to output_dir/subset
    """
    sio.mmwrite(f"{output_dir}/subset/matrix.mtx", matrix_subset)
    pd.DataFrame({"gene": [genes[i] for i in gene_indices]}).to_csv(
        f"{output_dir}/subset/genes.tsv", index=False, header=False
    )


def get_args():
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-d",
        "--data_dir",
        help="Directory containing files matrix.mtx, genes.tsv, metadata.tsv, and barcodes.csv -- standard 10X sequencing output",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-g",
        "--genes_of_interest",
        help="File containing genes of interest in the first column. Accepted file types: xlsx, xls, xlsm, xlsb, txt, tsv, csv",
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
        "-n",
        "--normalize",
        help="Option bool flag -- if true, performs natural log and library size normalization on the single cell counts matrix",
        action="store_true",
        required=False,
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()
    data_dir = args.data_dir
    genes_of_interest_path = args.genes_of_interest
    output_dir = args.output_dir
    norm = args.normalize

    # Step 1: Load 10X data matrix and gene list from data_dir, and list of genes of interest from provided csv
    # Accepts command line flag to normalize matrix while loading
    matrix, genes = load_single_cell(data_dir, normalize=norm)
    genes_of_interest = load_genes_of_interest(
        genes_of_interest_path, output_dir
    )  # Accepts output_dir because this function writes a copy of the input gene list for validation

    # Step 2: Count duplicate genes in input file to report in output_report.txt
    # Note: Duplicate genes are not actually removed in ths step -- that happens within the subset_matrix function
    initial_genes, number_dupes, duplicated_genes = count_duplicates(genes_of_interest)

    # Step 3: The whole point of this script, produces a reduced 10X matrix only containing the genes of interest
    gene_indices, not_found, matrix_subset = subset_matrix(
        genes, matrix, genes_of_interest
    )

    # Step 4: Print a message if we have any genes not found in the 10X matrix, or any duplicates that were removed
    # Note: The detailed information about this is found in the output report, this is just a heads up
    print_filtering_warnings(not_found, number_dupes, gene_indices)

    # Step 5: Write the output report and subset matrix, which is used by the R script later in this pipeline
    write_output_files(output_dir, matrix_subset, gene_indices, genes)
    write_output_report(
        initial_genes,
        number_dupes,
        not_found,
        gene_indices,
        duplicated_genes,
        output_file="output_report.txt",
    )
