CXX ?= clang++
CORE := core/src/*.cpp core/tools/*.cpp
FLAGS := -std=c++20 -Icore/include -Wall -Wextra -Wno-unused-parameter
WASMFLAGS := --target=wasm32 -O2 -ffreestanding -fno-exceptions -fno-rtti -nostdlib -mbulk-memory -mnontrapping-fptoint \
  -Wl,--no-entry -Wl,--strip-all -Wl,-z,stack-size=1048576 -Wl,--initial-memory=33554432

.PHONY: all wasm test clean
all: wasm test
build:
	mkdir -p build
wasm: | build
	clang++ $(FLAGS) $(WASMFLAGS) $(CORE) -o site/kinthread.wasm
test: | build
	$(CXX) $(FLAGS) -O2 -fsanitize=address,undefined $(CORE) core/tests/*.cpp -o build/core-tests
	./build/core-tests
clean:
	rm -rf build site/kinthread.wasm
