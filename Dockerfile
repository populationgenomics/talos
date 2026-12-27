# The single Talos image - the Python package, bcftools/htslib, echtvar, and SVAFotate.
#
# build with "docker build -t talos:13.0.5 ."

FROM python:3.13-slim-trixie AS base

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
        bzip2 \
        ca-certificates \
        git \
        gnupg \
        libbz2-1.0 \
        libcurl4 \
        libdeflate0 \
        liblzma5 \
        procps \
        wget \
        zip \
        zlib1g && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/*

FROM base AS compiler

# release assets can be replaced under the same tag, so pin the content too - update each hash with its version
ARG BCFTOOLS_VERSION=1.24
ARG BCFTOOLS_SHA256=8caddc22610ee2851666047c859bb91da0c1e32d0c2ec553db6f153ad130e46f

RUN apt-get update && apt-get install --no-install-recommends -y \
        gcc \
        libbz2-dev \
        libcurl4-openssl-dev \
        libdeflate-dev \
        liblzma-dev \
        libssl-dev \
        make \
        zlib1g-dev && \
    rm -rf /var/lib/apt/lists/* && \
    wget https://github.com/samtools/bcftools/releases/download/${BCFTOOLS_VERSION}/bcftools-${BCFTOOLS_VERSION}.tar.bz2 && \
    echo "${BCFTOOLS_SHA256}  bcftools-${BCFTOOLS_VERSION}.tar.bz2" | sha256sum -c - && \
    tar -xf bcftools-${BCFTOOLS_VERSION}.tar.bz2 && \
    cd bcftools-${BCFTOOLS_VERSION} && \
    ./configure --enable-libcurl --enable-s3 --enable-gcs --with-libdeflate --enable-bz2 --enable-lzma && \
    make && \
    strip bcftools plugins/*.so && \
    make DESTDIR=/bcftools_install install && \
    cd htslib-${BCFTOOLS_VERSION} && \
    make && \
    make DESTDIR=/bcftools_install install

FROM base AS talos

COPY --from=compiler /bcftools_install/usr/local/bin/* /usr/local/bin/
COPY --from=compiler /bcftools_install/usr/local/libexec/bcftools/* /usr/local/libexec/bcftools/

ARG ECHTVAR_VERSION=v0.2.4
ARG ECHTVAR_SHA256=2c425bad9a4e6aeeade5eeec229e7f887d7385642a0aada3a03909b6303f1e09
ENV VERSION=13.0.5

RUN wget -q -O /bin/echtvar "https://github.com/brentp/echtvar/releases/download/${ECHTVAR_VERSION}/echtvar-${ECHTVAR_VERSION}-x86_64-unknown-linux-musl" && \
    echo "${ECHTVAR_SHA256}  /bin/echtvar" | sha256sum -c - && \
    chmod +x /bin/echtvar

COPY --from=ghcr.io/astral-sh/uv:0.14 /uv /uvx /bin/

# Enable bytecode compilation
ENV UV_COMPILE_BYTECODE=1

# Copy from the cache instead of linking since it's a mounted volume
ENV UV_LINK_MODE=copy

WORKDIR /talos

# Install the project's dependencies using the lockfile and settings
RUN --mount=type=cache,target=/root/.cache/uv \
    --mount=type=bind,source=uv.lock,target=uv.lock \
    --mount=type=bind,source=pyproject.toml,target=pyproject.toml \
    uv sync --all-extras --frozen --no-install-project --no-dev

# Place executables in the environment at the front of the path
ENV PATH="/talos/.venv/bin:$PATH"

# Add in the additional requirements that are most likely to change.
COPY LICENSE pyproject.toml uv.lock README.md ./
COPY src src/
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --all-extras --frozen --no-dev

# both halves of the image have to survive each other's install - the Talos package and its cyvcf2,
# and the SVAFotate CLI. Cheap, and the failure mode it catches is otherwise a runtime one
RUN python -c "import talos, cyvcf2" && \
    bcftools --version && \
    tabix --version && \
    echtvar --version && \
    svafotate annotate -h

COPY echtvar echtvar/
