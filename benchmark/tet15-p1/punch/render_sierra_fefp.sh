#!/bin/bash
# Render the Sierra/SM case-B punch runs with the multiplicative J2 model
# (fefp) for fig:punch of the paper: six elements, h = a/2, a/4, a/8, at the
# last output (t = 1), with render.py, without color bars (the bar is drawn by
# compose_fields.py).  Run directories are those of the force and jump tables
# of the paper (Sierra handoff, 2026-11-30).  TET15-SR4 at a/8 stopped at
# t = 0.849 and is left out.  Usage: render_sierra_fefp.sh <out dir> [key ...]
out=${1:?out dir}; shift
S=$HOME/sierra/runs-tet15; F=$S/five-element-20261030/punch
declare -A RUN=(
  [sierra-ct-a0.1-fefp-B-h2]=$S/punch/runs/h2-B-ct-fefp/punch.e
  [sierra-ct-a0.1-fefp-B-h4]=$S/punch/runs/h4-B-ct-fefp/punch.e
  [sierra-ct-a0.1-fefp-B-h8]=$S/punch/runs/h8-B-ct-fefp/punch.e
  [sierra-ct-a0-fefp-B-h2]=$S/punch/runs/h2-B-ct0-fefp/punch.e
  [sierra-ct-a0-fefp-B-h4]=$S/punch/runs/h4-B-ct0-fefp/punch.e
  [sierra-ct-a0-fefp-B-h8]=$S/punch/runs/h8-B-ct0-fefp/punch.e
  [sierra-tet10-fefp-B-h2]=$F/tet10-B-h2/punch.e
  [sierra-tet10-fefp-B-h4]=$F/tet10-B-h4/punch.e
  [sierra-tet10-fefp-B-h8]=$F/tet10-B-h8/punch.e
  [sierra-tetra15-fefp-B-h2]=$S/punch/runs/h2-B-plain-fefp/punch.e
  [sierra-tetra15-fefp-B-h4]=$S/punch/runs/h4-B-plain-fefp/punch.e
  [sierra-tetra15-fefp-B-h8]=$F/tet15-B-h8/punch.e
  [sierra-tet15-sr4-fefp-B-h2]=$F/tet15d-B-h2/punch.e
  [sierra-tet15-sr4-fefp-B-h4]=$F/tet15d-B-h4-tr1e5/punch.e
  [sierra-tet15-p1-fefp-B-h2]=$S/punch/runs/h2-B-p1-fefp/punch.e
  [sierra-tet15-p1-fefp-B-h4]=$S/punch/runs/h4-B-p1-fefp/punch.e
  [sierra-tet15-p1-fefp-B-h8]=$S/punch/runs-remote/h8-B-p1-fefp-gdsw-cap200-tr1e4/punch-joined.e
)
keys=("$@"); [ ${#keys[@]} -eq 0 ] && keys=("${!RUN[@]}")
mkdir -p "$out"
for k in "${keys[@]}"; do
  echo "$k <- ${RUN[$k]}"
  pvpython "$(dirname "$0")/render.py" "${RUN[$k]}" "$out/punch-$k" p=-1.5e6:7.5e6 eqps=0:0.5 bar=off
done
# Composed for the paper (fig:punch) with:
#   python3 compose_fields.py <out dir> p meridian B -1.5e6 7.5e6 rainbow-uniform.json punch-B-p-meridian.png \
#     "sierra-ct-a0.1-fefp=CT10 (α = 0.1),sierra-ct-a0-fefp=CT10 (α = 0),sierra-tet10-fefp=TET10,sierra-tetra15-fefp=TET15,sierra-tet15-sr4-fefp=TET15-SR4,sierra-tet15-p1-fefp=TET15-P1" \
#     --levels 2,4,8 --transpose --punch
