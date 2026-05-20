#!/usr/bin/env bash

set -euo pipefail

if [[ -n "${BASH_SOURCE:-}" ]]; then
  SCRIPT_PATH="${BASH_SOURCE[0]}"
else
  SCRIPT_PATH="${(%):-%N}"
fi

PROJECT_ROOT="$(cd "$(dirname "${SCRIPT_PATH}")/.." && pwd)"
ROOT_PREFIX="${ROOT_PREFIX:-$(root-config --prefix)}"

if [[ ! -d "${PROJECT_ROOT}/.projenv" ]]; then
  echo "Missing virtual environment at ${PROJECT_ROOT}/.projenv"
  echo "Create it with: python3 -m venv .projenv"
  return 1 2>/dev/null || exit 1
fi

export ROOTSYS="${ROOT_PREFIX}"
export PATH="${ROOTSYS}/bin:${PATH}"
export LD_LIBRARY_PATH="${ROOTSYS}/lib:${LD_LIBRARY_PATH:-}"
export DYLD_LIBRARY_PATH="${ROOTSYS}/lib:${DYLD_LIBRARY_PATH:-}"

# shellcheck disable=SC1091
source "${PROJECT_ROOT}/.projenv/bin/activate"

export PROJECT_ROOT

echo "Activated .projenv with ROOT ${ROOTSYS}"
