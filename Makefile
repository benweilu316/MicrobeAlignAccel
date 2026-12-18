CXX ?= g++
CONDA_PREFIX ?= /data1/sunjs/anaconda3

CXXFLAGS := -O3 -std=c++20 -march=native -mtune=native -fopenmp -Wall -Wextra -Wno-unused-parameter
CXXFLAGS += -I$(CONDA_PREFIX)/include -Isrc
LDFLAGS  := -L$(CONDA_PREFIX)/lib -Wl,-rpath,$(CONDA_PREFIX)/lib -lisal -lhts -lz -lpthread -fopenmp

TARGET := bin/malign
SRCS   := src/main.cpp
HDRS   := src/fast_io.hpp src/qc_trim.hpp src/host_sieve.hpp src/kraken2_fast.hpp src/tier2_verify.hpp src/sc_pipeline.hpp src/meta_pipeline.hpp

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(SRCS) $(HDRS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $(SRCS) $(LDFLAGS)

clean:
	rm -rf bin
