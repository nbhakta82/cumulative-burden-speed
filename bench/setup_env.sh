#!/bin/bash
# Create the tools this project needs: R 4.5.3 (survival, cmprsk, mstate, reshape, reticulate, jsonlite),
# Python 3.12 (NumPy, Numba, pandas) and Rust, then build the Rust kernel.
#
#   bash bench/setup_env.sh
#
# Everything goes into $CB_LOCAL (default ~/cb-optimization-local), outside the synced project folder.
# Nothing is installed system-wide and no password is asked. Needs micromamba
# (https://mamba.readthedocs.io); give its path in MICROMAMBA if it is not on the PATH.
set -euo pipefail
CB_LOCAL="${CB_LOCAL:-$HOME/cb-optimization-local}"
MICROMAMBA="${MICROMAMBA:-micromamba}"
export MAMBA_ROOT_PREFIX="$CB_LOCAL/mamba"
mkdir -p "$CB_LOCAL/src"

if [ ! -x "$CB_LOCAL/env/bin/R" ]; then
"$MICROMAMBA" create -y -p "$CB_LOCAL/env" -c conda-forge --override-channels \
  r-base=4.5.3 r-survival r-cmprsk r-reshape r-data.table r-rcolorbrewer r-lattice r-viridislite r-rlang \
  r-reticulate r-jsonlite c-compiler cxx-compiler python=3.12 numpy numba pandas rust
fi

# the compilers of the environment must be on the PATH when R compiles a package
export PATH="$CB_LOCAL/env/bin:$PATH"

# mstate is not on conda-forge. Its source file is downloaded with curl and installed from the file, because
# R inside the environment could not verify CRAN's certificate on the hospital network.
curl -sS -o "$CB_LOCAL/src/mstate_0.3.3.tar.gz" https://cloud.r-project.org/src/contrib/mstate_0.3.3.tar.gz
"$CB_LOCAL/env/bin/R" CMD INSTALL "$CB_LOCAL/src/mstate_0.3.3.tar.gz"

source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
(cd "$CB_ROOT/rust" && cargo build --release)
echo "Ready. Next: source bench/env.sh"
