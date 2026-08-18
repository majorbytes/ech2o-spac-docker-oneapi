# ECH2O-SPAC — Intel oneAPI build
# ---------------------------------
# Compiles ech2o with the Intel oneAPI C++ compiler (icpx) and Intel's
# OpenMP runtime instead of g++/libgomp. The Intel compiler and OpenMP
# runtime are linked STATICALLY (-static-intel -qopenmp-link=static) so the
# resulting binary is self-contained and needs no Intel redistributables at
# run time.
#
# This is a single-stage build on the Intel oneAPI Base Toolkit image. That
# image is large, but it guarantees icpx and the Intel runtime are present and
# that the Armadillo/Boost ABI matches between build and run (no cross-stage
# SONAME mismatch). The PCRaster CSF library is linked statically from
# ech2o_spac_code/lib/libcsf64.a, exactly as in the g++ build.
#
# Alternative base: intel/oneapi-hpckit:latest (adds Fortran/MPI; also fine).

FROM intel/oneapi-basekit:latest

SHELL ["/bin/bash", "-c"]
ENV DEBIAN_FRONTEND=noninteractive

# make + the two external libraries the model links against.
# (The Intel image is Ubuntu-based, so apt works normally.)
RUN apt-get update && apt-get install -y --no-install-recommends \
        make \
        libarmadillo-dev \
        libboost-serialization-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY ech2o_spac_code/ ./ech2o_spac_code/

# Retarget the Eclipse-generated makefiles from g++/libgomp to icpx + Intel
# OpenMP, and link the Intel runtime + OpenMP statically. Portable -O3 tuning
# (no -xHost), so the binary runs on any x86-64 CPU.
WORKDIR /src/ech2o_spac_code/Release
RUN find . \( -name 'subdir.mk' -o -name 'makefile' \) -print0 | xargs -0 sed -i \
      -e 's/g++/icpx/g' \
      -e 's/-fopenmp/-qopenmp/g' \
      -e 's/-qopenmp -o "ech2o"/-qopenmp -O3 -static-intel -qopenmp-link=static -o "ech2o"/'

# Bring icpx onto PATH via the oneAPI environment, then build.
RUN source /opt/intel/oneapi/setvars.sh --force \
    && make -j"$(nproc)" \
    && test -x ./ech2o \
    && cp ./ech2o /usr/local/bin/ech2o

COPY entrypoint.sh /usr/local/bin/entrypoint.sh
RUN chmod +x /usr/local/bin/entrypoint.sh

# Persistent, assignable data directory (bind-mounted via docker-compose).
VOLUME ["/data"]
WORKDIR /data

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["/data/config.ini"]
