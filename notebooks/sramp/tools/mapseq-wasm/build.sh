#!/usr/bin/env bash
# Build mapseq.mjs + mapseq.wasm into $1 from the patched sources in the image the
# Dockerfile makes. The native build comes first: it writes config.h for both builds,
# lists eutils' objects, and leaves /src/MAPseq/mapseq, the patched source built
# natively, for parity checks and profiling.
set -euo pipefail
OUT=${1:-/dist}
# shellcheck disable=SC1091
source /emsdk/emsdk_env.sh >/dev/null 2>&1

cd /src/MAPseq
# configure.ac wants a README and the reference data, which MAPseq's search never reads.
cp README.md README
for f in mapref-3.0.fna mapref-3.0.fna.mscluster mapref-3.0.fna.ncbitax mapref-3.0.fna.otutax \
  mapref-3.0.gold.fna mapref-3.0.gold.fna.ncbitax mapref-3.0.otus.info; do touch "data/$f"; done
autoreconf -fi -I m4
./configure CXXFLAGS="-O2 -g"
# ponytail: the Makefile races on a generated header under -j; a serial pass finishes it.
make -j"$(nproc)" || make

# GSL for wasm32: eutils' RNG (ranlxd2) comes from it, as in bioconda's build.
cd /src/gsl
emconfigure ./configure --disable-shared --prefix=/opt/gsl-wasm CFLAGS="-O2"
emmake make -j"$(nproc)"
emmake make install

# A copy of the configured tree without ncurses, libdl and librt, which Emscripten lacks.
rm -rf /tmp/wt && cp -a /src/MAPseq /tmp/wt
cd /tmp/wt/libs/eutils
perl -0pi -e 's/#ifndef EUTILS_HAVE_(LIBNCURSES|LIBDL|LIBRT) *\n#define .*\n#endif *\n//g' eutils-config.h
sed -i -E '/HAVE_LIB(NCURSES|DL|RT)/d' config.h

F=(-DHAVE_CONFIG_H -I/opt/gsl-wasm/include -sUSE_ZLIB=1 -O2 -fdelayed-template-parsing -Wno-c++11-narrowing)
mkdir -p /tmp/eu /tmp/ms
# Every object the native eutils build made, except the ncurses-only terminal viewer.
for s in $(find .libs -name '*.o' -exec basename {} .o \; | grep -v '^etermviewer$'); do
  em++ "${F[@]}" -I. -DMODULEPATH='""' -DINCLUDEPATH='""' -DWEBHTMLPATH='""' -c "$s.cpp" -o "/tmp/eu/$s.o"
done
for s in ecorr edist eleastsquare estats estattest; do
  em++ "${F[@]}" -I. -I.. -c "sci/$s.cpp" -o "/tmp/eu/sci_$s.o"
done
emcc -O2 -c /build/stubs.c -o /tmp/eu/stubs.o
emar rcs /tmp/libeutils.a /tmp/eu/*.o

cd /tmp/wt
# musl, unlike glibc, does not bring MIN in with other headers.
for s in mapseq eseqdb eseqali eseq kmerseqtables-data; do
  em++ "${F[@]}" -DMAPSEQ_NO_THREADS -DDATAPATH='"/x"' -include sys/param.h -I. -I./libs -c "$s.cpp" -o "/tmp/ms/$s.o"
done
mkdir -p "$OUT"
em++ -O2 /tmp/ms/*.o /tmp/libeutils.a /opt/gsl-wasm/lib/libgsl.a /opt/gsl-wasm/lib/libgslcblas.a \
  -sUSE_ZLIB=1 -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=MAPseq -sINVOKE_RUN=0 -sEXIT_RUNTIME=1 \
  -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB -sFORCE_FILESYSTEM=1 \
  -sEXPORTED_RUNTIME_METHODS=FS,callMain -sENVIRONMENT=web,worker,node \
  -o "$OUT/mapseq.mjs"
