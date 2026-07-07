#!/bin/bash

# Defaults
ALL_GENES="/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/genes.csv"
CLEANUP=true
TRANSFORM="raw"
SPECIES="mouse" # Default to mouse so existing calls that omit --species keep working

Help() {
	echo "Usage: main.sh --mode [heatmap|violin] --region [cb | dien] --input-file FILE --output-dir DIR [options]"
	echo "       main.sh --mode [heatmap|violin] --region [cb | dien] --input-dir DIR --output-dir DIR [options]"
	echo ""
	echo "Provide only one of --input-dir or --input-file"
	echo "This pipeline can handle either a single input list from one experiment, or a directory containing multiple lists"
	echo "In the case of a single list, violin plots will be produced displaying the average expression of all genes in that list"
	echo "and the heatmap will display the expression of every gene in the list"
	echo "In the case of multiple lists, multiple violin plot figures will be produced"
	echo "and a single heatmap figure will be produced, where averages of each list are displayed (similar to violin plot single-list behavior)"

	echo ""
	echo "  --mode               heatmap or violin"
	echo "  --region             which region of the Allen Brain Cell Atlas do you wish to query: cb (cerebellum) or dien (diencephalon)"
	echo "  --input-file         single gene list file (mutually exclusive with --input-dir)"
	echo "  --input-dir          directory of gene list files (mutually exclusive with --input-file)"
	echo "  --output-dir         where results go"
	echo "  --all-genes          path to full gene list (default: $ALL_GENES)"
	echo "  --transform          (heatmap only) log, percent, or raw (default: raw)"
	echo "  --species            species of the input data: mouse or human (default: mouse)"
}

# Verify this 
while [[ $# -gt 0 ]]; do
	case "$1" in
		--mode)              MODE="$2";              shift 2 ;;
		--region)        REGION="$2";         shift 2 ;;
		--input-dir)         INPUT_DIR="$2";         shift 2 ;;
		--input-file)        INPUT_FILE="$2";        shift 2 ;;
		--output-dir)        OUTPUT_DIR="$2";        shift 2 ;;
		--all-genes)         ALL_GENES="$2";         shift 2 ;;
		--transform)         TRANSFORM="$2";         shift 2 ;;
		--species)           SPECIES="$2";           shift 2 ;;
		--help)              Help; exit 0 ;;
		*) echo "Unknown option: $1"; exit 1 ;;
	esac
done

error() { Help; echo ""; echo "Error: $1"; exit 1; }

# Check inputs
[[ -z "$MODE" ]]              && error "--mode required"
[[ -z "$OUTPUT_DIR" ]]        && error "--output-dir required"
[[ -n "$INPUT_DIR" && -n "$INPUT_FILE" ]] && error "--input-dir and --input-file are mutually exclusive"
[[ -z "$INPUT_DIR" && -z "$INPUT_FILE" ]] && error "one of --input-dir or --input-file required"

# Resolve output dir to an absolute path. The wrapper scripts cd into it, so a relative path would otherwise be applied twice and break. -m normalizes without requiring the dir to exist yet.
OUTPUT_DIR="$(realpath -m "$OUTPUT_DIR")"

# Launch pipeline

if [[ "$MODE" == "violin" ]]; then
	if [[ "$INPUT_DIR" ]]; then
		# I think this is too much of a pain in the ass to actually use
		# The only purpose is to avoid repeated calls when you have a bunch of files to analyze
		# But realistically you probably want these organzied differently and it's easier to just do it manually
		for input_file in "$INPUT_DIR"/*; do
			file_stem=$(basename "${input_file%.*}")
			sbatch --output="$OUTPUT_DIR/$file_stem/logs/violin_"$REGION".log" \
				/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/violins/violin_plots.sh \
				"$REGION" \
				"$OUTPUT_DIR/$file_stem" \
				"$input_file" \
				"$ALL_GENES" \
				"$SPECIES"
		done
	elif [[ "$INPUT_FILE" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/violin_"$REGION".log" \
			/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/violins/violin_plots.sh \
			"$REGION" \
			"$OUTPUT_DIR" \
			"$INPUT_FILE" \
			"$ALL_GENES" \
			"$SPECIES"
	else echo "You must provide one of --input-dir or --input-file containing genes of interest"; exit 1
	fi

elif [[ "$MODE" == "heatmap" ]]; then
	if [[ "$INPUT_DIR" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/heatmap_"$REGION"_"$TRANSFORM".log" /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/heatmap_multi_input.sh \
		$REGION \
		$OUTPUT_DIR \
		$INPUT_DIR \
		$ALL_GENES \
		$TRANSFORM \
		$SPECIES
			
	elif [[ "$INPUT_FILE" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/heatmap_"$REGION"_"$TRANSFORM".log" /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/heatmap_single_input.sh \
		$REGION \
		$OUTPUT_DIR \
		$INPUT_FILE \
		$ALL_GENES \
		$TRANSFORM \
		$SPECIES
	else echo "You must provide one of --input-dir or --input-file containing genes of interest"; exit 1
	fi
else
	error "--mode must be 'heatmap' or 'violin'"
fi

