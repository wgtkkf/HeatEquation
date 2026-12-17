# Official GCC13 docker image
FROM gcc:13

# Install CMake
RUN apt-get update && apt-get install -y \
    cmake \
    libeigen3-dev \
    && rm -rf /var/lib/apt/lists/*

# Create a working directory
WORKDIR /app

# Copy all from local to the working directory
COPY . /app

# Configure and build C++ project inside /app/cpp/build
RUN cmake -S cpp -B cpp/build && cmake --build cpp/build

# Run from /app/cpp so ../inputs resolves to /app/inputs
WORKDIR /app/cpp
CMD ["./build/bmt"]
