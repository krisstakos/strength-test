FROM ubuntu:22.04
RUN apt-get update && apt-get install -y --no-install-recommends g++ make cmake pkg-config git ca-certificates ocl-icd-libopencl1 libgl-dev \
	libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev libxext-dev && rm -rf /var/lib/apt/lists/*
# the window library as part of the program, in the version that the program is tested with
RUN git clone -q --depth 1 -b 3.3.10 https://github.com/glfw/glfw /glfw && cmake -S /glfw -B /glfw/build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
	-DGLFW_BUILD_EXAMPLES=OFF -DGLFW_BUILD_TESTS=OFF -DGLFW_BUILD_DOCS=OFF && cmake --build /glfw/build -j8 --target install
COPY pack.sh /pack.sh
