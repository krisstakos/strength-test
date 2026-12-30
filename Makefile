# Needs: g++, make, pkg-config, GLFW 3 and OpenGL headers, OpenCL loader
# (Debian/Ubuntu: sudo apt install g++ make pkg-config libglfw3-dev libgl-dev ocl-icd-libopencl1)
CXX ?= g++
T = third_party
UI = $(T)/imgui
INCLUDES = -isystem $(UI) -isystem $(T)/cgltf -isystem $(T)/lodepng -isystem $(T)/amgcl -isystem $(T)/vexcl -isystem $(T)/boost -isystem $(T)/opencl
CLFLAGS = -DAMGCL_NO_BOOST -DVEXCL_BACKEND_OPENCL -DVEXCL_HAVE_OPENCL_HPP -DCL_HPP_TARGET_OPENCL_VERSION=120 -DCL_HPP_MINIMUM_OPENCL_VERSION=120 -DCL_TARGET_OPENCL_VERSION=120 -DCL_HPP_ENABLE_EXCEPTIONS
CXXFLAGS = -std=c++17 -O2 -fopenmp -pthread -Wall -Wextra -MMD -MP $(INCLUDES) $(shell pkg-config --cflags glfw3)
LDLIBS = -l:libOpenCL.so.1 $(shell pkg-config --libs glfw3 gl) -ldl
SRC = $(wildcard src/*.cpp) $(wildcard $(UI)/*.cpp $(UI)/backends/*.cpp) $(T)/lodepng/lodepng.cpp
OBJ = $(SRC:%.cpp=build/%.o)

strength-test: $(OBJ)
	$(CXX) -fopenmp -pthread $^ -o $@ $(LDLIBS)
build/src/linear.o build/src/multigrid.o: CXXFLAGS += $(CLFLAGS)
build/%.o: %.cpp | $(T)/amgcl/LICENSE.md $(T)/vexcl/LICENSE.md
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -c $< -o $@
$(T)/amgcl/LICENSE.md $(T)/vexcl/LICENSE.md:
	git submodule update --init
test: strength-test
	./strength-test --test
clean:
	rm -rf build strength-test
.PHONY: test clean
-include $(OBJ:.o=.d)
