#!/bin/zsh
# Two-night inversion from the photometry tables to the 3D page.  Run from the project folder; about 45 minutes on 8 cores.
#   src/run_inversion.sh [seconds per search stage, default 45] [seconds of sampling, default 1200]
set -e
PY=~/.venvs/astro313/bin/python; A=${1:-45}; B=${2:-1200}; export PYTHONPATH=src OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
$PY src/make_structure.py; $PY src/prepare_nights.py; $PY src/inertia_prior.py; rm -f data/noise_model.json
NUMBA_NUM_THREADS=8 $PY src/search_tables.py $(seq -180 22.5 157.5)
for a in "-180 -157.5 -135" "-112.5 -90 -67.5" "-45 -22.5 0" "22.5 45 67.5 90" "112.5 135 157.5"; do $PY src/search_spin.py real $A ${=a} & done; wait
for w in 0 1 2 3 4; do $PY src/search_wobble.py real $w 5 $A & done; wait
for w in 0 1 2 3; do $PY src/refine_modes.py $w 4 12 & done; wait
for w in 0 1 2 3 4; do $PY src/search_massbudget.py $w $A & done; wait
for w in 0 1 2 3 4; do $PY src/search_antenna.py $w $A & done; wait
$PY src/collect_modes.py; NUMBA_NUM_THREADS=8 $PY src/prepare_posterior.py tables A B C E
for m in A B C E; do $PY src/prepare_posterior.py refine $m & done; wait
$PY src/prepare_posterior.py noise A B C E; for m in A B E; do $PY src/prepare_posterior.py compare $m & done; wait
NUMBA_NUM_THREADS=8 $PY -c "import posterior as Q; Q.Problem('C', dstep=15., half=12, M=dict(model='mass', delta=0., x=[0.] * 14))"
for w in 0 1 2 3; do $PY src/search_hop.py mass $w $A & $PY src/search_hop.py free $w $A & done; wait
for w in 0 1 2 3 4; do $PY src/search_opposite.py $w & done; wait
$PY src/select_final.py; src/run_chains.sh $B
$PY src/merge_chains.py A B C D E synth; $PY src/calibration.py; $PY src/noise_check.py; $PY src/results.py; $PY src/checks.py
for f in 10 11 12 13; do $PY src/plot_inversion.py $f & done; wait
$PY src/build_viewer3d.py; $PY src/test_viewer.py tumbling_3d.html
