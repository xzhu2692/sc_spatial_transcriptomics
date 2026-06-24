#!/usr/bin/env bash
# ============================================================
# Create a conda environment for single-cell and spatial analysis
# ============================================================

conda create -n sc_spatial_env python=3.10 -y
conda activate sc_spatial_env

# Install core packages.
pip install -r Python/requirements.txt

# Optional: install Jupyter support.
pip install jupyterlab ipykernel
python -m ipykernel install --user --name sc_spatial_env --display-name "sc_spatial_env"

echo "Environment sc_spatial_env is ready."
