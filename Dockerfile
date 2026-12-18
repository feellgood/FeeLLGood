########################################################################
# Fisrt stage: build feeLLGood.

FROM ubuntu:26.04 AS build

WORKDIR /root/src

# Copy the repository.
COPY . FeeLLGood/

# Install the build dependencies.
RUN apt-get update && apt-get install -y sudo python3 python3-pip
RUN bash FeeLLGood/ci-tests/install-dependencies.sh -g

# Build and install.
RUN cd FeeLLGood && \
    sed -i 's/-march=native/-mavx2/' src/CMakeLists.txt && \
    cmake . && make -j $(nproc) && make install

########################################################################
# Second stage: install with only the runtime dependencies.

FROM ubuntu:26.04

LABEL description="This is an experimental image for running feeLLGood"
LABEL website="https://feellgood.neel.cnrs.fr/"

# Install the runtime libraries only (not the headers).
RUN apt-get update && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y \
    libyaml-cpp0.8 libduktape207 libann0 libtbb12 libgomp1 && \
    rm -rf /var/lib/apt/lists/*

# Grab the compiled binary from the build stage.
COPY --from=build /usr/local/bin/feellgood /usr/local/bin/
