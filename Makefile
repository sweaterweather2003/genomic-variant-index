CXX      ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pthread
SRC      = src/bench.cpp
HDR      = $(wildcard src/*.hpp)

all: build/bench

build/bench: $(SRC) $(HDR)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(SRC) -o $@

build/memory_bench: src/memory_bench.cpp $(HDR)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) src/memory_bench.cpp -o $@

build/test_index: tests/test_index.cpp $(HDR)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) tests/test_index.cpp -o $@

build/query_worker: src/web_query.cpp $(HDR)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) src/web_query.cpp -o $@

data/demo.vcf:
	python3 scripts/gen_demo_vcf.py --out $@

web: build/query_worker data/demo.vcf
	python3 -m uvicorn web.app:app --host 0.0.0.0 --port $${PORT:-10000}

data/variants.vcf:
	python3 scripts/gen_vcf.py --out $@

run: build/bench data/variants.vcf
	./build/bench --vcf data/variants.vcf --out results
	python3 scripts/analyze.py

verify: build/bench data/variants.vcf
	./build/bench --vcf data/variants.vcf --threads 4 --par-threshold 0 --verify-only

test: build/test_index
	./build/test_index
	python3 -m unittest discover -s tests -p "test_*.py"

memory: build/memory_bench data/variants.vcf
	python3 scripts/measure_memory.py --vcf data/variants.vcf

clean:
	rm -rf build

.PHONY: all run verify test memory web clean
