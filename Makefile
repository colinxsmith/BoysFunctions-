CXX ?= g++
OPT ?= -O2
CXXFLAGS ?= $(OPT) -Wall -Wextra -pedantic
CXX_STANDARD := -std=c++17

TARGETS := fzero fM 

.PHONY: all clean

all: $(TARGETS)

fzero: fzero.cpp
	$(CXX) $(CXXFLAGS) $(CXX_STANDARD)  $< -o $@

FM: FM.cpp
	$(CXX) $(CXXFLAGS) $(CXX_STANDARD) $< -o $@


fM: fM.cpp
	$(CXX) $(CXXFLAGS) $(CXX_STANDARD) $< -o $@
fzero: fzero.cpp
	$(CXX) $(CXXFLAGS) $(CXX_STANDARD) $< -o $@

clean:
	rm -f $(TARGETS)
