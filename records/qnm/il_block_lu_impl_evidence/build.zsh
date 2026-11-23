#!/bin/zsh
set -eu
cd "$1"
shift
cp tests/CI/para_panel.f90 src/para_panel.f90
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 2 --target "$@"
