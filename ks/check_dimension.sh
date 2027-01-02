#!/usr/bin/env bash
# Rebuild the multiplier lists and verify all rank and template certificates.
# Requires Bash, GNU C++20, xz, and Python 3 with NumPy and SymPy. See six_dense.md for SAT.
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

python3 ks/route_b_examples.py
python3 ks/route_b_rank.py
python3 ks/route_b_exact.py
python3 ks/dimension_bounds.py
python3 ks/pair_cover.py
python3 ks/dimension_paths.py
python3 ks/shared_paths.py
python3 -I ks/shared/check_geometry.py
python3 -I ks/shared/route_b_lift.py
python3 ks/shared/verify_ray.py 1801 3457
python3 -I ks/shared/parity_paths_check.py
python3 -I ks/shared/parity_paths_gap.py
python3 ks/cycle_cancellation.py
python3 -I ks/parity11.py
python3 -I ks/support3/check.py
python3 -I ks/support9/check.py
python3 -I ks/support10/check.py
python3 -I ks/support11/check.py
python3 -I ks/hit/check.py
python3 -I ks/hit/hidden.py
python3 -I ks/hit/complement/check.py
python3 -I ks/hit/complement/gap.py
python3 -I ks/hit/fourtriples/check.py
python3 -I ks/hit/eleven/four.py
python3 -I ks/hit/eleven/five.py
python3 -I ks/hit4/check.py
python3 -I ks/hit4/gap.py
python3 -I ks/fourfour/support3.py
python3 -I ks/support35/check.py
python3 -I ks/support36/check.py
python3 -I ks/hit5/check.py
python3 -I ks/hit5/count.py
python3 -I ks/fourfour/check.py
python3 -I ks/fourk6/check.py
g++ -O3 -std=c++20 -DCOLUMNS=7 ks/three_chain.cpp -o "$work/three_chain"
"$work/three_chain"
python3 -I ks/flat_by_pair.py
python3 ks/flat_density_check.py
python3 -I -S ks/density/check.py
python3 -I -S ks/density/exclusive.py
python3 -I -S ks/density/example.py
python3 -I -S ks/angle27.py
python3 -I -S ks/universal12.py
g++ -O3 -std=c++17 ks/nine_support.cpp -o "$work/nine_support"
g++ -O3 -std=c++17 ks/nine_pairs.cpp -o "$work/nine_pairs"
"$work/nine_support" 25 > "$work/supports.txt"
test "$(wc -l < "$work/supports.txt")" -eq 555
"$work/nine_pairs" 25 < "$work/supports.txt"
g++ -O3 -std=c++20 ks/double4.cpp -o "$work/double4"
"$work/double4"
g++ -O3 -march=native -std=c++20 ks/four_five.cpp -o "$work/four_five"
"$work/four_five"
g++ -O3 -std=c++20 ks/eight.cpp -o "$work/eight"
"$work/eight"
g++ -O3 -march=native -std=c++20 ks/nine.cpp -o "$work/nine"
"$work/nine"
g++ -O3 -march=native -std=c++20 ks/ten_four.cpp -o "$work/ten_four"
"$work/ten_four"

g++ -O3 -std=c++17 ks/multiplier_enumerate.cpp -o "$work/base"
g++ -O3 -std=c++17 ks/multiplier_audit/enumerate6.cpp -o "$work/list"
g++ -O3 -std=c++17 ks/multiplier_audit/alternative6.cpp -o "$work/alt"
g++ -O3 -std=c++17 ks/multiplier_audit/localcheck.cpp -o "$work/local"
"$work/base" > "$work/base.txt" 2> "$work/base.log"
cmp ks/multiplier_census.txt "$work/base.txt"
python3 ks/multiplier_census.py "$work/base.txt"

"$work/list" > "$work/lists.txt" 2> "$work/lists.log"
cat ks/multiplier_census.txt ks/index6/census.txt | cmp - "$work/lists.txt"
"$work/alt" > "$work/alt.txt" 2> "$work/alt.log"
cmp ks/index6/census.txt "$work/alt.txt"
xz -dc ks/index6/local.txt.xz | "$work/local" "$work/alt.txt" > "$work/left.txt"
python3 -u ks/multiplier_index6.py "$work/left.txt"
python3 ks/multiplier_fourth_witness.py

"$work/list" --templates > "$work/all.txt" 2> "$work/all.log"
"$work/alt" --templates > "$work/second.txt" 2> "$work/second.log"
grep '^6 ' "$work/all.txt" | cmp - "$work/second.txt"
xz -dc ks/index6/template_local.txt.xz | "$work/local" "$work/all.txt" > "$work/others.txt"
python3 ks/multiplier_templates.py "$work/all.txt" "$work/others.txt"
