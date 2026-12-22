#!/usr/bin/env bash
# Clone CALVADOS at the tested commit, apply the go-interfaces patch,
# create the pipenv environment and run the tests.
set -euo pipefail
cd "$(dirname "$0")"

PYTHON=${PYTHON:-python3}     # e.g. PYTHON=3.11 or PYTHON=/usr/bin/python3.11
CALVADOS_COMMIT=b17e2552561cb447f7394da7eed3f4029f569fbd   # KULL-Centre main, 1 Dec 2026, v0.9.1

if [ ! -d CALVADOS ]; then
    git clone https://github.com/KULL-Centre/CALVADOS.git CALVADOS
fi
cd CALVADOS
if git rev-parse --verify -q go-interfaces >/dev/null; then
    echo "CALVADOS: branch go-interfaces exists, leaving it as is"
    git checkout -q go-interfaces
else
    git checkout -q -b go-interfaces "$CALVADOS_COMMIT"
    git apply ../patches/calvados_go_interfaces.patch
    echo "CALVADOS: patch applied on $CALVADOS_COMMIT (branch go-interfaces, uncommitted)"
fi
cd ..

pipenv --python "$PYTHON" install
pipenv run python -m pytest -q CALVADOS/tests/test_go_interfaces.py
pipenv run python -c "import openmm; print('OpenMM', openmm.__version__, [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])"
