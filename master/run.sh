#!/bin/bash
#SBATCH --job-name=gwasphere
#SBATCH --partition=YOUR_PARTITION
#SBATCH --nodelist=YOUR_COMPUTE_NODE
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=/your/path/gwasphere_%j.out
#SBATCH --error=/your/path/gwasphere_%j.err

# =============================================================================
# run.sh — Launch the GWASphere master Shiny app
#
# Usage:
#   sbatch run.sh              # submit to SLURM (recommended on HPC)
#   bash run.sh                # run interactively (local/debug)
#
# To access from your local machine, open an SSH tunnel:
#   ssh -L 3838:COMPUTE_NODE:3838 username@login_node
# then open http://localhost:3838 in your browser.
# =============================================================================

# =============================================================================
# CONFIGURATION
# =============================================================================

# Where the job was submitted, to save the history:
export GWASPHERE_STATE_DIR="${GWASPHERE_STATE_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"

# Parse optional parameters
while getopts ":g:" opt; do
    case $opt in
        g) GWASPHERE_BASE_DIR="$OPTARG" ;;
        \?) echo "Invalid option: -$OPTARG" >&2; exit 1 ;;
        :) echo "Option -$OPTARG requires an argument." >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

# GWASphere base dir. Priority: 1) -g option  2) variable already set in the
# environment  3) auto-detect: the parent folder of the folder containing run.sh
if [[ -z "${GWASPHERE_BASE_DIR:-}" ]]; then
    if [[ -n "${SLURM_JOB_ID:-}" ]]; then
        # Under sbatch the script runs from a copy in SLURM's spool directory:
        # ask SLURM for the path of the original script.
        RUN_SH=$(scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p')
    else
        RUN_SH="${BASH_SOURCE[0]}"
    fi
    GWASPHERE_BASE_DIR="$(cd "$(dirname "$RUN_SH")/.." && pwd)"
fi
GWASPHERE_BASE_DIR="${GWASPHERE_BASE_DIR%/}"   # strip trailing slash

if [[ ! -f "$GWASPHERE_BASE_DIR/1.Regenie/app.R" || ! -d "$GWASPHERE_BASE_DIR/master" ]]; then
    echo "[ERROR] '$GWASPHERE_BASE_DIR' does not look like the GWASphere folder" >&2
    echo "        (1.Regenie/app.R or master/ not found). Use: sbatch run.sh -g /path/to/gwasphere" >&2
    exit 1
fi

export GWASPHERE_BASE_DIR
echo "Using GWASphere path: $GWASPHERE_BASE_DIR"

# Java — edit if 'java' is not in your PATH
export NXF_JAVA_HOME="/usr/lib/jvm/java-21-openjdk-amd64"
#export NXF_JAVA_HOME="${NXF_JAVA_HOME:-}"
#[[ -n "$NXF_JAVA_HOME" ]] && export PATH="$NXF_JAVA_HOME/bin:$PATH"

# Nextflow — edit if 'nextflow' is not in your PATH
#export NEXTFLOW_BIN="$HOME/bin/nextflow"
export NEXTFLOW_BIN="$(command -v nextflow)"

# Path to the tools folder — edit if you extracted tools to a custom location
export GWASPHERE_TOOLS_DIR="${GWASPHERE_TOOLS_DIR:-$HOME/gwasphere_tools}"

# Ollama — edit if you set up Ollama in a custom location
export OLLAMA_DIR="${OLLAMA_DIR:-$HOME/gwasphere_tools/ollama}"
export OLLAMA_MODELS="${OLLAMA_DIR}/models"

SCRIPT_DIR="${GWASPHERE_BASE_DIR}/master"

echo "========================================"
echo "Checking pipeline configuration..."
echo "========================================"

ERRORS=0

# 1. Check Java
echo ""
echo "[1/4] Checking Java..."

if [[ -z "${NXF_JAVA_HOME:-}" ]]; then
    echo "[ERROR] NXF_JAVA_HOME is not defined."
    ((ERRORS++))
elif [[ ! -d "$NXF_JAVA_HOME" ]]; then
    echo "[ERROR] Java directory does not exist: $NXF_JAVA_HOME"
    ((ERRORS++))
elif [[ ! -x "$NXF_JAVA_HOME/bin/java" ]]; then
    echo "[ERROR] Java executable not found or not executable: $NXF_JAVA_HOME/bin/java"
    ((ERRORS++))
else
    JAVA_VERSION=$("$NXF_JAVA_HOME/bin/java" -version 2>&1 | head -n 1)
    echo "[OK] Java found: $NXF_JAVA_HOME"
    echo "[OK] $JAVA_VERSION"
fi

# 2. Check Nextflow
echo ""
echo "[2/4] Checking Nextflow..."

if [[ -z "${NEXTFLOW_BIN:-}" ]]; then
    echo "[ERROR] NEXTFLOW_BIN is not defined."
    ((ERRORS++))
elif [[ ! -f "$NEXTFLOW_BIN" ]]; then
    echo "[ERROR] Nextflow file does not exist: $NEXTFLOW_BIN"
    ((ERRORS++))
elif [[ ! -x "$NEXTFLOW_BIN" ]]; then
    echo "[ERROR] Nextflow is not executable: $NEXTFLOW_BIN"
    ((ERRORS++))
else
    echo "[OK] Nextflow found: $NEXTFLOW_BIN"

    if ! "$NEXTFLOW_BIN" -version >/dev/null 2>&1; then
        echo "[ERROR] Nextflow could not be executed."
        ((ERRORS++))
    else
        echo "[OK] Nextflow is executable."
    fi
fi

# 3. Check tools directory
echo ""
echo "[3/4] Checking GWASphere tools directory..."

if [[ -z "${GWASPHERE_TOOLS_DIR:-}" ]]; then
    echo "[ERROR] GWASPHERE_TOOLS_DIR is not defined."
    ((ERRORS++))
elif [[ ! -d "$GWASPHERE_TOOLS_DIR" ]]; then
    echo "[ERROR] Tools directory does not exist: $GWASPHERE_TOOLS_DIR"
    ((ERRORS++))
elif [[ ! -r "$GWASPHERE_TOOLS_DIR" || ! -x "$GWASPHERE_TOOLS_DIR" ]]; then
    echo "[ERROR] Tools directory is not accessible: $GWASPHERE_TOOLS_DIR"
    ((ERRORS++))
else
    echo "[OK] Tools directory found: $GWASPHERE_TOOLS_DIR"
fi

# 4. Check master/ directory
echo ""
echo "[4/4] Checking gwasphere/master directory..."

if [[ -z "${SCRIPT_DIR:-}" ]]; then
    echo "[ERROR] GWASPHERE_TOOLS_DIR is not defined."
    ((ERRORS++))
elif [[ ! -d "$SCRIPT_DIR" ]]; then
    echo "[ERROR] Master directory does not exist: $GWASPHERE_TOOLS_DIR"
    ((ERRORS++))
elif [[ ! -r "$SCRIPT_DIR" || ! -x "$SCRIPT_DIR" ]]; then
    echo "[ERROR] Master directory is not accessible: $SCRIPT_DIR"
    ((ERRORS++))
else
    echo "[OK] Master directory found: $SCRIPT_DIR"
fi

# 5. Check if Ollama model
echo ""
echo "[Extra] Checking Ollama directory..."

if [[ -z "${OLLAMA_DIR:-}" ]]; then
    echo "[SKIP] OLLAMA_DIR is not defined, skipping check."
elif [[ ! -d "$OLLAMA_DIR" ]]; then
    echo "[ERROR] Ollama directory does not exist: $SCRIPT_DIR"
    ((ERRORS++))
elif [[ ! -r "$OLLAMA_DIR" || ! -x "$OLLAMA_DIR" ]]; then
    echo "[ERROR] Ollama directory is not accessible: $OLLAMA_DIR"
    ((ERRORS++))
else
    echo "[OK] Ollama directory found: $OLLAMA_DIR"
fi

# ============================================================
# Final report:
# ============================================================

echo ""
echo "========================================"

if [[ "$ERRORS" -gt 0 ]]; then
    echo "[FAILED] Configuration validation failed!"
    echo "Found $ERRORS error(s)."
    echo "Please check the paths before launching the pipeline."
    echo "========================================"
    exit 1
else
    echo "[SUCCESS] All paths validated successfully!"
    echo "Launching pipeline..."
    echo "========================================"
fi

# =============================================================================

export LANG=en_US.UTF-8
export LC_ALL=en_US.UTF-8

PORT=3838 
HOST="0.0.0.0"

echo "HOST value: '$HOST'"
while [[ $# -gt 0 ]]; do
  case $1 in
    --port) PORT="$2"; shift 2 ;;
    --host) HOST="$2"; shift 2 ;;
    --help)
      echo "Usage: sbatch run.sh  or  bash run.sh [--port N] [--host H]"
      exit 0 ;;
    *) echo "Unknown argument: $1"; exit 1 ;;
  esac
done

# Activate conda environment
if command -v conda &>/dev/null; then
  source "$(conda info --base)/etc/profile.d/conda.sh"
  if conda env list | grep -q "gwasphere"; then
    conda activate gwasphere
    echo "[run.sh] Conda env: gwasphere"
  else
    echo "[run.sh] WARNING: gwasphere env not found. Run: conda env create -f environment.yml"
  fi
fi

# -----------------------------------------------------------------------------
# Access token: the interface opens only with http://localhost:PORT/?token=...
# A new random token is created at every start. It is printed below and saved
# in a file readable only by you; the log files of this job are made private too.
# -----------------------------------------------------------------------------
GWASPHERE_TOKEN="$(head -c 24 /dev/urandom | od -An -tx1 | tr -d ' \n')"
export GWASPHERE_TOKEN
TOKEN_FILE="${GWASPHERE_STATE_DIR}/.gwasphere_token"
( umask 077; printf 'http://localhost:%s/?token=%s\n' "$PORT" "$GWASPHERE_TOKEN" > "$TOKEN_FILE" )
if [[ -n "${SLURM_JOB_ID:-}" ]] && command -v scontrol >/dev/null 2>&1; then
  for f in $(scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Std\(Out\|Err\)=\(.*\)$/\2/p'); do
    [[ -f "$f" ]] && chmod 600 "$f"
  done
fi

# =============================================================================

echo ""
echo "=============================================="
echo "  GWASphere"
echo "=============================================="
echo "  Base dir:    ${GWASPHERE_BASE_DIR}"
echo "  Tools dir:   ${GWASPHERE_TOOLS_DIR}"
echo "  Nextflow:    ${NEXTFLOW_BIN}"
echo "  Java home:   ${NXF_JAVA_HOME:-system default}"
echo "  URL:         http://localhost:${PORT}/?token=${GWASPHERE_TOKEN}"
echo "               (also saved in ${TOKEN_FILE})"
echo "=============================================="
echo ""

Rscript -e "shiny::runApp('${SCRIPT_DIR}', host='0.0.0.0', port=${PORT}, launch.browser=FALSE)"
