CXX      := g++
# Identical flags for every competitor, including the DIMACS solver.
CXXFLAGS := -O3 -march=native -DNDEBUG
OURS     := -std=c++20 -Wall -Wextra
HDR      := src/heaps.hpp src/graph.hpp src/dijkstra.hpp src/algos.hpp

all: build/bench build/test build/mlb

build/bench: src/bench.cpp $(HDR) | build
	$(CXX) $(CXXFLAGS) $(OURS) -o $@ src/bench.cpp
build/test: src/test.cpp $(HDR) | build
	$(CXX) $(CXXFLAGS) $(OURS) -o $@ src/test.cpp
build/test-san: src/test.cpp $(HDR) | build
	$(CXX) -std=c++20 -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -o $@ src/test.cpp

# DIMACS Challenge reference solver (multi-level buckets), fetched by get_data.sh
MLB := third_party/dimacs-ch9/solvers/mlb-dimacs
build/mlb: | build
	cd $(MLB) && $(CXX) $(CXXFLAGS) -w -std=gnu++98 -o ../../../../build/mlb main.cc sp.cc smartq.cc parser_gr.cc timer.cc parser_ss.cc -lm
	cd $(MLB) && $(CXX) $(CXXFLAGS) -w -std=gnu++98 -DCHECKSUM -o ../../../../build/mlbC main.cc sp.cc smartq.cc parser_gr.cc timer.cc parser_ss.cc -lm

build:
	mkdir -p build

check: build/test build/test-san
	./build/test-san
	./build/test

clean:
	rm -rf build

# valgrind 3.22 cannot decode AVX-512, so the cache simulation uses a portable build
build/bench-cg: src/bench.cpp $(HDR) | build
	$(CXX) -O3 -march=x86-64-v2 -DNDEBUG $(OURS) -o $@ src/bench.cpp
