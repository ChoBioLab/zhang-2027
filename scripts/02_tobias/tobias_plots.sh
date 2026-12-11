set -euo pipefail

while read -r name; do
    echo "========== Checking TF: ${name} =========="

    # Find matching subdirectory (prefix match, first hit only)
    dir=$(find . -maxdepth 1 -type d -name "${name}*" -printf "%f\n" | head -n 1)

    if [ -z "$dir" ]; then
        echo "WARNING: No subdirectory starting with '${name}' found. Skipping."
        echo
        continue
    fi

    echo "Matched directory: ${dir}"

    bed="/mnt/data1/jzhang/projects/perianal-cd/analysis/TOBIAS/results/ms-seurat-annotation/${dir}/beds/${dir}_all.bed"

    if [ ! -f "$bed" ]; then
        echo "WARNING: BED file not found: $bed. Skipping."
        echo
        continue
    fi

    echo "Running TF: ${dir}"

    TOBIAS PlotAggregate \
        --TFBS "$bed" \
        --signals /mnt/data1/jzhang/projects/perianal-cd/analysis/TOBIAS/results/ms-seurat-annotation/*_corrected.bw \
        --signal-labels Dendritic-cell Endothelial Macrophage Mast-cell myofibroblast_smooth-muscle Neuronal-glial Stromal-1 Stromal-2 \
        --output /mnt/data1/jzhang/projects/perianal-cd/analysis/TOBIAS/results/plotaggregate_ms/${dir}_corrected_comparison_all.pdf \
        --share_y both \
        --plot_boundaries \
        --signal-on-x

    echo "Completed: ${name}"
    echo

done < /mnt/data1/jzhang/projects/perianal-cd/analysis/TOBIAS/results/scplus-ms-TF-names.txt

echo "All available TFs processed."