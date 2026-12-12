CC = gcc
CFLAGS = -O2 -Wall -Wextra -std=c11
OMPFLAGS = -fopenmp
OMPLIBS = -fopenmp

# Apple clang needs the Homebrew libomp paths.
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  CC = clang
  OMP_PREFIX = /opt/homebrew/opt/libomp
  OMPFLAGS = -Xpreprocessor -fopenmp -I$(OMP_PREFIX)/include
  OMPLIBS = -L$(OMP_PREFIX)/lib -lomp
endif

.PHONY: all clean generator

all: dijkstra_openmp graph_generator

dijkstra_openmp: dijkstra_openmp.c
	$(CC) $(CFLAGS) $(OMPFLAGS) -o $@ $< $(OMPLIBS)

graph_generator: graph_generator.c
	$(CC) $(CFLAGS) -o $@ $<

clean:
	rm -f dijkstra_openmp graph_generator
