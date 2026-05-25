#!/usr/bin/env python
from collections import Counter
import pandas as pd
import argparse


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
        g.lower(): i for i, g in enumerate(genes)
    }  # All genes are made lowercase to ensure case insensitive search
    for gene in genes_of_interest:
        if gene in gene_set:
           continue 
        else:
            not_found.append(gene)


    return not_found


def load_genes_of_interest(genes_of_interest_path, all_genes_path, output_dir):
    """
    Input:
        - genes_of_interest_path: Str, file path to genes of interest. Must have genes in the first column, with a header. Accepted file types: xlsx, xls, xlsm, xlsb, txt, tsv, csv
        - all_genes_path: Str, file path to the single-cell atlas gene list (csv, no header; genes read from the second column, index 1).
        - output_dir: Str, path to output directory. A copy of the parsed input gene list is written here as initial_input.csv for validation.

    Output:
        - genes_of_interest: List, parsed genes of interest, lowercased and stripped of surrounding whitespace/quotes.
        - genes: List, full atlas gene list pulled from all_genes_path.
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

    genes_of_interest = [
        str(gene).lower().strip().strip("\"'") for gene in genes_of_interest
    ]  # Making all lowercase for purposes of matching against single cell dataset, removing quotes and spaces
    # Could maybe do this later? People would probably prefer output information to be in the case they submit
    # TODO: Or just create a lowercase copy for matching and report the upper case genes in the output report

    genes = pd.read_csv(all_genes_path, header=None)[ # Full list of genes in single cell atlas
        1
    ].tolist()  # Gene symbols live in the second column (index 1) of the atlas gene file

    output_file = f"{output_dir}/initial_input.csv"
    with open(output_file, "w") as fh:
        for gene in genes_of_interest:
            fh.write(f"{gene}\n")

    return genes_of_interest, genes

def write_output_report(
    initial_genes,
    number_dupes,
    not_found,
    cleaned_genes,
    duplicated_genes,
    output_file="output_report.txt",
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
    with open(f"{output_dir}/input_genes.csv", "w") as fh:
        for gene in cleaned_genes:
            fh.write(f"{gene}\n")

    return cleaned_genes


def get_args():
    parser = argparse.ArgumentParser(description="")
    parser.add_argument(
        "-a",
        "--all_genes",
        help="Path to a csv (no header) containing the full gene list of the single-cell atlas; gene symbols are read from the second column.",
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
    return parser.parse_args()


if __name__ == "__main__":
    args = get_args()
    all_genes = args.all_genes
    genes_of_interest_path = args.genes_of_interest
    output_dir = args.output_dir

    # Step 1: Parse the input gene list and the atlas gene list. Also writes initial_input.csv to output_dir for validation.
    genes_of_interest, all_genes = load_genes_of_interest(
        genes_of_interest_path, all_genes, output_dir
    )

    # Step 2: Count duplicate gene copies for reporting. Deduplication itself happens later in write_final_gene_list().
    initial_genes, number_dupes, duplicated_genes = count_duplicates(genes_of_interest)

    # Step 3: Identify genes that don't exist in the single-cell atlas.
    not_found = check_not_found(all_genes, genes_of_interest)

    # Step 4: Print a heads-up to the terminal if anything was filtered. Detailed info goes to the output report.
    print_filtering_warnings(not_found, number_dupes, genes_of_interest)

    # Step 5: Build the final cleaned gene list (deduped + atlas-present) and write it to {output_dir}/gene_input.csv for the R script.
    cleaned_genes = write_final_gene_list(genes_of_interest, not_found, output_dir)

    # Step 6: Write the human-readable output report.
    write_output_report(
        initial_genes,
        number_dupes,
        not_found,
        cleaned_genes,
        duplicated_genes,
        output_file=f"{output_dir}/output_report.txt",
    )

