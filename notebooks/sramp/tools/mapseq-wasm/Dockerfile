# MAPseq 2.1.1b (AAP's bioconda build) for WebAssembly, plus a native build of the same
# patched source for parity checks and profiling.  tools/README.md builds it into public/vendor/mapseq/.
FROM debian:bookworm-slim
RUN apt-get update -qq && apt-get install -y -qq --no-install-recommends \
      build-essential autoconf automake libtool pkg-config zlib1g-dev libncurses-dev libgsl-dev subversion git \
      ca-certificates curl python3 xz-utils valgrind time >/dev/null && rm -rf /var/lib/apt/lists/*
ARG EMSDK_VERSION=3.1.74
RUN git clone -q --depth 1 https://github.com/emscripten-core/emsdk.git /emsdk \
 && /emsdk/emsdk install ${EMSDK_VERSION} && /emsdk/emsdk activate ${EMSDK_VERSION} >/dev/null
# Sources: MAPseq at the bioconda tag, eutils at the revision its bootstrap pins.
ARG MAPSEQ_REF=v2.1.1b
RUN git clone -q --depth 1 -b ${MAPSEQ_REF} https://github.com/meringlab/MAPseq.git /src/MAPseq \
 && svn co -q --non-interactive --trust-server-cert-failures=unknown-ca,cn-mismatch,expired,not-yet-valid,other \
      -r 1194 https://www.konceptfx.com/svn/eutils /src/MAPseq/libs/eutils
WORKDIR /src/MAPseq
# GSL: bioconda's mapseq links libgsl.so.25 (GSL 2.7), and eutils' RNG (ranlxd2) comes from it.
ARG GSL_VERSION=2.7.1
RUN curl -sL https://ftp.gnu.org/gnu/gsl/gsl-${GSL_VERSION}.tar.gz | tar -xz -C /src && mv /src/gsl-${GSL_VERSION} /src/gsl
COPY patches /build/patches
COPY build.sh stubs.c /build/
RUN patch -p1 < /build/patches/mapseq-memory-and-no-threads.patch \
 && patch -p1 < /build/patches/eutils-clang.patch \
 && patch -p1 < /build/patches/mapseq-dropkmers.patch \
 && /build/build.sh /dist >/build/build.log 2>&1 || { tail -40 /build/build.log; exit 1; }
