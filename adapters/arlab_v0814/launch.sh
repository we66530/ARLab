#!/usr/bin/env bash
set -e
mountpoint -q /mnt/arlab || bash "$HOME/bin/mount_arlab.sh"
mountpoint -q /mnt/arlab
source /mnt/arlab/scripts/arlab_env.sh
export ARLAB_MD_ROOT="${ARLAB_MD_ROOT:-/mnt/arlab/results/arlab_v08}"
cd /mnt/arlab/workspace/arlab_v0814
exec /mnt/arlab/envs/arlab_complex_md/bin/python -m streamlit run app.py --server.address 127.0.0.1 --server.port 8521
