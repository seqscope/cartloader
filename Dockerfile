# Use Ubuntu 22.04 as the base ()
FROM ubuntu:22.04

# Use an official Python runtime as a parent image
# FROM python:3.10-slim

# Set environment variables
ENV DEBIAN_FRONTEND=noninteractive

# ===============================
# Install system dependencies
# ===============================

# Install system dependencies
RUN apt-get update && apt-get install -y \
    build-essential \
    git \
    cmake \
    pkg-config \
    wget \
    curl \
    gzip \
    pigz \
    perl \
    tabix \
    bc \
    jq \
    python3 \
    python3-pip \
    python3-dev \
    python-is-python3 \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    autoconf \
    automake \
    libtool \
    libdeflate-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libgdal-dev \
    libtbb-dev \
    libopencv-dev \
    gdal-bin \
    imagemagick \
    libpng-dev \
    r-base \
    && apt-get clean && rm -rf /var/lib/apt/lists/*


# Upgrade pip and install aws-cli
RUN python3 -m pip install --upgrade pip && \
    python3 -m pip install awscli parquet-tools

# ===============================
# Install cartloader
# ===============================

# Set working directory
WORKDIR /app

# Clone the cartloader repository 
# 1. Update certificates and Git
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    git \
    && update-ca-certificates

# 2. Increase Git's HTTP buffer size to prevent timeout drops
RUN git config --global http.postBuffer 524288000

# 3. Clone exactly the commit being released. installation/docker_release.sh passes the
#    commit of the checkout it runs from; a plain `docker build .` builds main.
ARG CARTLOADER_REF=main
LABEL org.opencontainers.image.source="https://github.com/seqscope/cartloader" \
      org.opencontainers.image.revision="${CARTLOADER_REF}"
RUN git clone https://github.com/seqscope/cartloader.git && \
    cd cartloader && \
    git checkout "${CARTLOADER_REF}" && \
    git submodule update --init --recursive

# Set working directory to the cloned repository
WORKDIR /app/cartloader/submodules

RUN bash -x build.sh && cp pmtiles/pmtiles /usr/local/bin/ && \
    cp tippecanoe/tippecanoe /usr/local/bin/ && \
    cp spatula/bin/spatula /usr/local/bin/ && \
    cp pmpoint/bin/pmpoint /usr/local/bin/ && \
    cp punkst/bin/punkst /usr/local/bin/ && \
    cp geotiff2pmtiles/geotiff2pmtiles /usr/local/bin/ 

WORKDIR /app/cartloader

# Install R dependencies
RUN Rscript installation/install_r_packages.R

# Install cartloader with its Python dependencies (declared in pyproject.toml), including
# the optional [ai] extra for AI annotation. Editable, since the package reads assets/ and
# the submodule binaries from the checkout.
RUN python3 -m pip install --no-cache-dir -e ".[ai]"

# ===============================
# Add a test dataset
# ===============================
RUN mkdir -p /app/data && \
    wget https://zenodo.org/records/17953582/files/seqscope_starter.std.tar.gz && \
    tar -xzf seqscope_starter.std.tar.gz -C /app/data && \
    rm seqscope_starter.std.tar.gz

# ===============================
# entrypoint 
# ===============================
# Command to run when starting the container
COPY ./entrypoint.sh /
RUN chmod 755 /entrypoint.sh
ENTRYPOINT ["/entrypoint.sh"]
# Set a default command (fallback if no args passed)
# CMD ["bash"]
CMD []
