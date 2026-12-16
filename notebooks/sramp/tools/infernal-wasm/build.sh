#!/usr/bin/env bash
# Build cmsearch.mjs + cmsearch.wasm into $1 from Infernal's source, after a native build
# of the same source (/opt/infernal-native/bin), whose cmfetch cuts Rfam's SSU rRNA
# models out (ssu.cm) and whose cmsearch the wasm one is checked against.
set -euo pipefail
OUT=${1:-/dist}
# shellcheck disable=SC1091
source /emsdk/emsdk_env.sh >/dev/null 2>&1
SRC=$(ls -d /src/infernal-*)

cp -a "$SRC" /tmp/native && cd /tmp/native
./configure --prefix=/opt/infernal-native
make -j"$(nproc)" && make install

# wasm32: SSE through Emscripten's SIMD128 translation (wasm-patch.sh); one thread, no MPI.
cp -a "$SRC" /tmp/wasm && cd /tmp/wasm
/build/wasm-patch.sh .
emconfigure ./configure --host=x86_64-pc-linux-gnu --enable-sse --disable-neon --disable-vmx --disable-threads --disable-mpi \
  CFLAGS="-O3 -msimd128 -msse -msse2 -msse3 -mssse3 -msse4.1"
emmake make -j"$(nproc)"
mkdir -p "$OUT"
cd src
emcc -O3 -msimd128 cmsearch.o libinfernal.a ../hmmer/src/libhmmer.a ../easel/libeasel.a \
  ../hmmer/libdivsufsort/libdivsufsort.a -lm \
  -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=CMSEARCH -sINVOKE_RUN=0 -sEXIT_RUNTIME=1 \
  -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB -sFORCE_FILESYSTEM=1 \
  -sEXPORTED_RUNTIME_METHODS=FS,callMain -sENVIRONMENT=web,worker,node \
  -o "$OUT/cmsearch.mjs"

# Rfam's bacterial and archaeal SSU rRNA families, with their gathering thresholds.
/opt/infernal-native/bin/cmfetch --index /src/Rfam.cm
/opt/infernal-native/bin/cmfetch /src/Rfam.cm RF00177 > "$OUT/ssu.cm"
/opt/infernal-native/bin/cmfetch /src/Rfam.cm RF01959 >> "$OUT/ssu.cm"
cp "$SRC/LICENSE" "$OUT/infernal-LICENSE"
ls -la "$OUT"
