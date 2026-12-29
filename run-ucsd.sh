#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# Install or repair the user environment, then run one UCSD-PTGBM session.
set -eo pipefail
umask 077
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
method=${1:-both}
case "$method" in
  tractseg) backend=--without-images ;;
  kul|both) backend=--rootless ;;
  *) echo "Usage: ./run-ucsd.sh [both|kul|tractseg] [--resume]" >&2; exit 2 ;;
esac
if (( $# > 2 )) || [[ $# == 2 && $2 != --resume ]]; then
    echo "Expected optional --resume" >&2
    exit 2
fi
root=${DUALTRACT_ROOT:-"$HOME/.local/share/dualtract"}
export DUALTRACT_ROOT="$(realpath -m "$root")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
start=$SECONDS
./setup.sh "$backend"
source "$DUALTRACT_ROOT/activate.sh"
export FS_LICENSE="${FS_LICENSE:-$FREESURFER_HOME/license.txt}"
export OMP_NUM_THREADS=8 ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TERM="${TERM:-dumb}"
if [[ $method != tractseg ]]; then export DUALTRACT_KUL_BACKEND=rootless; fi
export DUALTRACT_SETUP_SECONDS=$((SECONDS-start))
echo "Setup and checks took $DUALTRACT_SETUP_SECONDS seconds."
exec python -u setup/ucsd.py "$@"
