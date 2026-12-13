#!/bin/sh
# Build libtrammel.so for ARMv8.0 (Cortex-A53, no LSE atomics): SolveSpace 3.3's constraint solver (solver/) and its surface
# kernel (kernel/) in one library with a C API (solver/tsolve.h, kernel/sskernel.h). Runs inside the trammel-engine-lab
# container, with the repository at /t:
#   docker build -t trammel-engine-lab native/docker
#   docker run --rm --platform linux/arm64 -v $PWD:/t -w /t trammel-engine-lab sh native/build.sh
# The solver's copy of SolveSpace's containers and maths is compiled in namespace SlvsSolver, the kernel's in SolveSpace, so
# the two copies do not collide.
# Whittle: a copy of ../../trammel/native with whittle.diff applied (sk_extrude_vec, sk_transform, the two kernel fixes for
# skewed planar faces). Only sk_* and ts_* are exported. Run from the Whittle folder, mounted at /t.
set -e
PIDS=
N=/t/native
O=$N/build/obj
rm -rf $O; mkdir -p $O
FLAGS="-O2 -march=armv8-a -mno-outline-atomics -fPIC -std=c++17 -DNDEBUG -w"
cd $N/kernel
for f in kernel.cpp ss/util.cpp ss/polygon.cpp ss/mesh.cpp ss/bsp.cpp ss/exportstep.cpp ss/srf/boolean.cpp ss/srf/curve.cpp \
         ss/srf/merge.cpp ss/srf/ratpoly.cpp ss/srf/raycast.cpp ss/srf/shell.cpp ss/srf/surface.cpp ss/srf/surfinter.cpp \
         ss/srf/triangulate.cpp; do
  g++ $FLAGS -Iss -c $f -o $O/k_$(echo $f | tr / _).o & PIDS="$PIDS $!"
done
cd $N/solver
for f in tsolve.cpp constrainteq.cpp entity.cpp expr.cpp system.cpp util.cpp; do
  g++ $FLAGS -DLIBRARY -DSolveSpace=SlvsSolver -I. -I/usr/include/eigen3 -c $f -o $O/s_$f.o & PIDS="$PIDS $!"
done
for p in $PIDS; do wait $p || { echo "compile failed"; exit 1; }; done
g++ -shared -o $N/build/libtrammel.so $O/*.o -Wl,--version-script=$N/exports.map -static-libstdc++ -static-libgcc -Wl,-z,defs
cp $N/build/libtrammel.so $N/build/libtrammel.unstripped.so
strip $N/build/libtrammel.so
ls -la $N/build/libtrammel.so
readelf -d $N/build/libtrammel.so | grep NEEDED
echo "LSE instructions (must be in libgcc's run-time-checked helpers only):"
objdump -d $N/build/libtrammel.so | grep -cE '\s(ldadd|swp|cas|ldclr|ldset)[a-z]*\s' || true
cp $N/build/libtrammel.so /t/engine/libtrammel.so  # Whittle: /t is the Whittle folder, so this is its own engine copy
