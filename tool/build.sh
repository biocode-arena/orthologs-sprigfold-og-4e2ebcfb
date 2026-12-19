#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
"${CXX:-g++}" -std=c++17 -O3 -march=native -fopenmp main.cpp -o sprig
