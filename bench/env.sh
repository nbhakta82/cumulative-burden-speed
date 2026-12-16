# Source this file before running anything:  source bench/env.sh
# Tools (R, Python, Rust) and everything large or machine-specific live outside the synced project folder.
export CB_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# the tools live in ../local next to project/ on a cluster, in ~/cb-optimization-local on a laptop
if [ -z "${CB_LOCAL:-}" ]; then
  if [ -d "$CB_ROOT/../local/env" ]; then CB_LOCAL="$(cd "$CB_ROOT/.." && pwd)/local"; else CB_LOCAL="$HOME/cb-optimization-local"; fi
fi
export CB_LOCAL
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
