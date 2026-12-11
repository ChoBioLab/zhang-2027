#!/usr/bin/env bash
# run_all.sh  —  Execute the full pipeline in order.
# Usage: bash run_all.sh

set -euo pipefail

export PYTHONUNBUFFERED=1          # ← flush Python output immediately

ENV="scenic_gsea"
LOG_DIR="outputs/logs"
mkdir -p "$LOG_DIR"
LOGFILE="$LOG_DIR/pipeline_$(date +%Y%m%d_%H%M%S).log"

source "$(conda info --base)/etc/profile.d/conda.sh"

if ! conda env list | grep -q "scenic_gsea"; then
    echo "Creating conda env from envs/scenic_gsea.yml..."
    conda env create -f envs/scenic_gsea.yml -y
fi

echo "─────────────────────────────────────────────"
echo "  Activating env: $ENV"
echo "  Log file: $LOGFILE"
echo "─────────────────────────────────────────────"
conda activate "$ENV"

run_step() {
    local step="$1"; local script="$2"
    echo ""
    echo "══════════════════════════════════════════════" | tee -a "$LOGFILE"
    echo "  STEP $step: $script" | tee -a "$LOGFILE"
    echo "══════════════════════════════════════════════" | tee -a "$LOGFILE"
    # stdout + stderr both go to terminal AND log file
    python "$script" 2>&1 | tee -a "$LOGFILE"
    # propagate non-zero exit through tee
    test "${PIPESTATUS[0]}" -eq 0
}

run_step 1 01_preprocess.py
run_step 2 02_overlap_matrix.py
run_step 3 03_pathway_enrichment.py
run_step 4 04_network_analysis.py
run_step 5 05_focused_tfs.py
run_step 6 06_visualize.py

echo ""
echo "Pipeline complete. All outputs in outputs/"
echo "Full log: $LOGFILE"
