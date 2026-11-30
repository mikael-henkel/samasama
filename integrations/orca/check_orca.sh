#!/bin/sh
# Compila o slice_mesh() do OrcaSlicer com o patch do SNAM, sem montar o Orca
# inteiro: só os .cpp de que o fatiamento precisa, e liga com as libs do
# sistema (TBB, Boost.Log, GMP, MPFR). Depois fatia cada .obj com e sem
# SNAM_EXACT_SLICE=1.
#
# Uso: ./check_orca.sh <checkout do OrcaSlicer com o patch> <build do samasama> modelo.obj...
# Ubuntu 24.04: sudo apt install libeigen3-dev libboost-all-dev libtbb-dev libcereal-dev libgmp-dev libmpfr-dev
set -e
ORCA=$(cd "$1" && pwd); SNAMB=$(cd "$2" && pwd); shift 2
HERE=$(cd "$(dirname "$0")" && pwd); SNAM=$(cd "$HERE/../.." && pwd)
O=${TMPDIR:-/tmp}/orca_slice_check; mkdir -p "$O"
sed -e 's/@SLIC3R_APP_NAME@/OrcaSlicer/;s/@SLIC3R_APP_KEY@/OrcaSlicer/;s/@[A-Z_]*@/0/g' \
    "$ORCA/src/libslic3r/libslic3r_version.h.in" > "$O/libslic3r_version.h"
I="-DBOOST_LOG_DYN_LINK -I$ORCA/src -I$ORCA/src/libslic3r -I$ORCA/deps_src -I$ORCA/deps_src/admesh
   -I$ORCA/deps_src/clipper2/include -I$ORCA/deps_src/libigl -I$ORCA/deps_src/semver -I$ORCA/deps_src/qhull/src
   -I$O -I/usr/include/eigen3 -I$SNAM/include -I$HERE"
for f in Polygon MultiPoint TriangleMesh Point Line Polyline BoundingBox ExPolygon; do
    g++ -std=c++17 -O2 $I -c "$ORCA/src/libslic3r/$f.cpp" -o "$O/$f.o" &
done
g++ -std=c++17 -O2 -DSLIC3R_WITH_SNAM $I -c "$ORCA/src/libslic3r/TriangleMeshSlicer.cpp" -o "$O/tms.o" &
g++ -std=c++17 -O2 $I -c "$HERE/orca_slice_check.cpp" -o "$O/check.o" &
wait
echo 'double SCALING_FACTOR = 0.000001;' > "$O/glue.cpp"
g++ -c "$O/glue.cpp" -o "$O/glue.o"
# O resto do libslic3r que esses .cpp citam não é chamado pelo slice_mesh().
g++ "$O"/*.o "$SNAMB/integrations/orca/libsnam_slice.a" "$SNAMB/libsnam.a" -lmpfr -lgmp -ltbb -ltbbmalloc \
    -lboost_log -lboost_thread -lpthread -Wl,--unresolved-symbols=ignore-all -o "$O/orca_slice_check" 2>/dev/null
for m in "$@"; do
    for a in 0 17; do
        echo "$(basename "$m"), inclinado $a°"
        printf '  float: '; "$O/orca_slice_check" "$m" $a 2>/dev/null | tail -1
        printf '  SNAM:  '; SNAM_EXACT_SLICE=1 "$O/orca_slice_check" "$m" $a 2>/dev/null | tail -1
    done
done
