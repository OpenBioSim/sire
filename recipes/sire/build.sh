#!/usr/bin/env bash

# Build script for Sire conda-forge package.

# Exit immediately on error.
set -e

# Fail, rather than silently skip, if the GPU-resident QM library can't be built on Linux.
if [[ "$(uname)" == "Linux" ]]; then
    export SIRE_REQUIRE_OPENMM_CUDA=1
fi

# Build/install Sire.
python setup.py install
