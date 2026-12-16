# Source this file before running anything:  source bench/env.sh
# Tools (R, Python, Rust) and everything large or machine-specific live outside the synced project folder.
export CB_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export CB_LOCAL="${CB_LOCAL:-$HOME/cb-optimization-local}"
export CB_RUNS="${CB_RUNS:-$CB_LOCAL/runs}"
export PATH="$CB_LOCAL/env/bin:$PATH"
export CARGO_TARGET_DIR="$CB_LOCAL/rust-target"
export PYTHONPYCACHEPREFIX="$CB_LOCAL/pycache"
export NUMBA_CACHE_DIR="$CB_LOCAL/numba-cache"
export PYTHONPATH="$CB_ROOT/python${PYTHONPATH:+:$PYTHONPATH}"
export RETICULATE_PYTHON="$CB_LOCAL/env/bin/python"
case "$(uname)" in Darwin) CB_LIB_EXT=dylib ;; *) CB_LIB_EXT=so ;; esac
export CB_RUST_LIB="$CARGO_TARGET_DIR/release/libcbkernel.$CB_LIB_EXT"
export CB_RUST_BIN="$CARGO_TARGET_DIR/release/cbkernel"
