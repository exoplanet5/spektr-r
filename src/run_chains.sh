#!/bin/zsh
# Final chains: two ensembles for A and C, one for the others.   src/run_chains.sh [seconds, default 1200]
export PYTHONPATH=src OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
for a in "A 0" "A 1" "C 0" "C 1" "B 0" "D 0" "E 0" "synth 0"; do nice -n 5 ~/.venvs/astro313/bin/python -u src/posterior.py ${a% *} ${1:-1200} ${a#* } > data/posterior_${a% *}_${a#* }.log 2>&1 & done; wait; tail -qn 1 data/posterior_*_?.log
