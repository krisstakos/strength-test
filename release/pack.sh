#!/bin/bash
# Runs in the container: /source -> /out
set -e
name=strength-test
mkdir /tmp/work && cd /tmp/work
cp -r /source/{src,third_party,testdata,Makefile,README.md,VALIDATION.md,LICENSE.md} .
# the program looks for its own copies of these two libraries first
make -s -j8 LDLIBS="-static-libstdc++ -static-libgcc -Wl,-rpath,'\$\$ORIGIN/lib' -l:libOpenCL.so.1 $(pkg-config --static --libs glfw3) -lGL -ldl"
strip $name
out=/tmp/pack/$name
mkdir -p $out/{lib,licenses,pictures}
cp -r $name README.md VALIDATION.md LICENSE.md testdata $out/
for p in $(grep -oh "pictures/[a-z-]*\.png" README.md | sort -u); do cp /source/$p $out/pictures/; done
cp -L /usr/lib/x86_64-linux-gnu/{libOpenCL.so.1,libgomp.so.1} $out/lib/
for l in third_party/*/LICENSE*; do cp $l $out/licenses/$(basename $(dirname $l)).txt; done
cp /glfw/LICENSE.md $out/licenses/glfw.txt
cp /usr/share/doc/ocl-icd-libopencl1/copyright $out/licenses/ocl-icd.txt
cp /usr/share/doc/libgomp1/copyright $out/licenses/gcc-runtime.txt
tar -C /tmp/pack --owner=0 --group=0 --numeric-owner -czf /out/$name-linux-x86_64.tar.gz $name
(cd /out && sha256sum $name-linux-x86_64.tar.gz > SHA256SUMS)
