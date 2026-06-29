CXX := $(shell root-config --cxx)
CXXFLAGS := -O2 -Wall -Wextra -std=c++17 $(shell root-config --cflags)
LDFLAGS := $(shell root-config --libs)

TARGETS := mass_ratio_histograms pt_ratio_histograms
MASS_SRC := src/mass_ratio_histograms.cpp
PT_SRC := src/pt_ratio_histograms.cpp

.PHONY: all clean

all: $(TARGETS)

mass_ratio_histograms: $(MASS_SRC)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

pt_ratio_histograms: $(PT_SRC)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

clean:
	rm -f $(TARGETS)
