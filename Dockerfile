# syntax=docker/dockerfile:1

# ==============================================================================
# Stage 1: Build HyPhy 3 from source (C++20 + OpenMP)
# ==============================================================================
FROM ubuntu:24.04 AS builder

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    ninja-build \
    git \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src

COPY CMakeLists.txt /src/
COPY cmake/ /src/cmake/
COPY include/ /src/include/
COPY src/ /src/src/
COPY viz/ /src/viz/

RUN cmake -S /src -B /build -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DHYPHY3_GIT_COMMIT=docker \
    -DHYPHY3_BUILD_TESTS=OFF \
    -DHYPHY3_ENABLE_SQLITE=OFF \
    && cmake --build /build -j2 --target \
        hyphy3 \
        hyphy3-fel \
        hyphy3-contrast-fel \
        hyphy3-meme \
        hyphy3-busted \
        hyphy3-busted-ph \
        hyphy3-absrel \
        hyphy3-relax \
        hyphy3-fubar \
        hyphy3-prime \
        hyphy3-toggle \
        hyphy3-forecast \
        hyphy3-gard \
        hyphy3-slac \
        hyphy3-dfel \
        hyphy3-mss \
        hyphy3-ohmic \
        hyphy3-tree \
        hyphy3-joint-align \
        hyphy3-characterize \
        hyphy3-walrus \
        hyphy3-expcm \
        hyphy3-esm-busted \
        hyphy3-esm-fel \
        hyphy3-esm-meme \
        hyphy3-esm-relax \
        hyphy3-esm-contrast-fel \
        hyphy3-hyphaeon-gen \
        hyphy3-code-scan \
        hyphy3-dual-frame \
        hyphy3-report \
    && strip /build/hyphy3 /build/hyphy3-*

# ==============================================================================
# Stage 2: Minimal runtime image
# ==============================================================================
FROM ubuntu:24.04 AS runtime

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    libgomp1 \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/hyphy3 /usr/local/bin/
COPY --from=builder /build/hyphy3-* /usr/local/bin/

WORKDIR /data

# No ENTRYPOINT, so workflow engines (Snakemake, Nextflow, apptainer exec, ...)
# can run their own shell command in the container. Usage:
#   docker run --rm IMAGE                                   # prints hyphy3 help
#   docker run --rm -v "$PWD":/data IMAGE hyphy3 busted ... # run an analysis
#   docker run --rm IMAGE hyphy3-fel --help                # standalone apps
CMD ["hyphy3", "--help"]
