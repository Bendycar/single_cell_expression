#!/usr/bin/env python
from collections import Counter
import scipy.io as sio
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
    """
    if not_found:
        print(
            f"Warning: {len(not_found)} genes from gene list provided were not found in the single cell dataset:"
        )
        print("See output report for list of genes removed from list for analysis")

    if number_dupes > 0:
        print(
            f"Warning: {number_dupes} genes were found to appear multiple times, and were removed from the final data set"
        )
        print(f"{len(gene_indices)} genes remain\n")
        print("See output report for detailed breakdown")


def subset_matrix(genes, matrix, genes_of_interest):
    """
    Input:
        - genes: List, of genes in entire single-cell dataset. Comes from load_inputs() function.
        - matrix: Expression matrix from single-cell dataset. Comes from load_inputs() function.
        - genes_of_interest: List, of genes for analysis. Comes from load_inputs() function. Should be raw input to begin with, then is deduplicated within this function.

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


def load_inputs(data_dir, genes_of_interest, output_dir):
    """
    Input:
        - data_dir: Str, directory containing single-cell expression data. Must include only "matrix.mtx" and "genes.tsv" for this function, and "metadata.tsv" and "barcodes.tsv" for the R script. Command line argument.
        - genes_of_interest: Str, file path to genes of interest csv. Must be formatted to have genes in the first column, assuming with a header. Command line argument. TODO: Allow for different filetypes
        - output_dir: Str, path to output directory. Used to output genes of interest for validation.

    Output:
        - matrix: Single-cell expression matrix, used as input for subset
        - genes: List, all genes included in single-cell study
        - genes_of_interest: List, all genes we are interested in subsetting

    This function opens the single-cell data directory to load the expression matrix and list of genes. It also loads our genes of interest, and writes a file containing just this list for validation.
    """

    matrix = sio.mmread(f"{data_dir}/matrix.mtx").tocsr()  # type: ignore
    # The .tocsr() method is needed in order for the slicing operation later on in the subset_matrix function (matrix_subset = matrix[gene_indices, :]) to work

    genes = pd.read_csv(f"{data_dir}/genes.tsv", header=None)[
        0
    ].tolist()  # Captures list of genes in the first column -- this will not work if the file is organized differently!
    # This should work with no problem because the format of gene lists from a single-cell sequencing run should be standardized

    genes_of_interest = pd.read_csv(genes_of_interest)
    genes_of_interest = genes_of_interest.iloc[
        :, 0
    ].tolist()  # Same as above, but this assumes there IS a header line

    genes_of_interest.to_csv(
        f"{output_dir}/initial_input.csv", index=False, header=False
    )  # Writing initial gene list to a file so people can view what is being used to make sure it matches up with what they expect
    genes_of_interest = [g.lower() for g in genes_of_interest]
    return matrix, genes, genes_of_interest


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
        help="Directory containing files matrix.mtx, genes.tsv, and barcodes.csv -- standard 10X sequencing output",
        type=str,
        required=True,
    )
    parser.add_argument(
        "-g",
        "--genes_of_interest",
        help="Csv file containing genes of interest in the first column",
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
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()
    data_dir = args.data_dir
    genes_of_interest = args.genes_of_interest
    output_dir = args.output_dir

    # Step 1: Load 10X data matrix and gene list from data_dir, and list of genes of interest from provided csv
    matrix, genes, genes_of_interest = load_inputs(
        data_dir, genes_of_interest, output_dir
    )

    # TODO: Add better way to validate or otherwise make inputting the gene list easier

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
