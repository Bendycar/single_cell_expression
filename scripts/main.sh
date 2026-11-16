#!/bin/bash

# Defaults
ALL_GENES="/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/data/genes.csv"
CLEANUP=true # TODO: Make this actually do something lol
TRANSFORM="raw"
SPECIES="mouse" # Default to mouse so existing calls that omit --species keep working

Help() {
	echo "Usage: main.sh --mode [heatmap|violin] --region [cb | dien] --input-file FILE --output-dir DIR [options]"

	echo ""
	echo "  --mode               heatmap or violin"
	echo "  --region             which region of the Allen Brain Cell Atlas do you wish to query: cb (cerebellum) or dien (diencephalon)"
	echo "  --input-file         list of genes from bulk RNA-seq experiment"
	echo "  --output-dir         where results go"
	echo "  --all-genes          path to full gene list for reference (default: $ALL_GENES)"
	echo "  --transform          (heatmap only) log, percent, or raw (default: raw)"
	echo "  --species            species of the input data: mouse or human (default: mouse)"
}

# Verify this 
while [[ $# -gt 0 ]]; do
	case "$1" in
		--mode)              MODE="$2";              shift 2 ;;
		--region)        REGION="$2";         shift 2 ;;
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
[[ -z "$INPUT_FILE" ]] && error "--input-file required"

OUTPUT_DIR="$(realpath -m "$OUTPUT_DIR")"
INPUT_FILE="$(realpath -m "$INPUT_FILE")"

# Launch pipeline

if [[ "$MODE" == "violin" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/violin_"$REGION".log" \
			/network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/violins/violin_plots.sh \
			"$REGION" \
			"$OUTPUT_DIR" \
			"$INPUT_FILE" \
			"$ALL_GENES" \
			"$SPECIES"

elif [[ "$MODE" == "heatmap" ]]; then
		sbatch --output="$OUTPUT_DIR/logs/heatmap_"$REGION"_"$TRANSFORM".log" /network/rit/lab/shorrock_lab/All-Sequencing-Data/shorrock_lab_pipelines/single_cell_expression/scripts/heatmap/heatmap_single_input.sh \
		$REGION \
		$OUTPUT_DIR \
		$INPUT_FILE \
		$ALL_GENES \
		$TRANSFORM \
		$SPECIES
else
	error "--mode must be 'heatmap' or 'violin'"
fi

