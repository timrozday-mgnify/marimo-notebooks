# Infernal 1.1.5's cmsearch for WebAssembly (SSU rRNA genes found in an uploaded genome
# assembly, on the page), a native build of the same source for parity checks, and
# Rfam 15.0's bacterial and archaeal SSU rRNA models. tools/README.md builds it
# into public/vendor/infernal/.
FROM debian:bookworm-slim
RUN apt-get update -qq && apt-get install -y -qq --no-install-recommends \
      build-essential ca-certificates curl git python3 xz-utils perl >/dev/null && rm -rf /var/lib/apt/lists/*
ARG EMSDK_VERSION=3.1.74
RUN git clone -q --depth 1 https://github.com/emscripten-core/emsdk.git /emsdk \
 && /emsdk/emsdk install ${EMSDK_VERSION} && /emsdk/emsdk activate ${EMSDK_VERSION} >/dev/null
ARG INFERNAL_VERSION=1.1.5
RUN mkdir -p /src && curl -sL http://eddylab.org/software/infernal/infernal-${INFERNAL_VERSION}.tar.gz | tar -xz -C /src
ARG RFAM_VERSION=15.0
RUN curl -sL https://ftp.ebi.ac.uk/pub/databases/Rfam/${RFAM_VERSION}/Rfam.cm.gz | gunzip > /src/Rfam.cm
COPY build.sh wasm-patch.sh /build/
RUN /build/build.sh /dist >/build/build.log 2>&1 || { tail -60 /build/build.log; exit 1; }
