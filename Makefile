# Makefile - partitionnement spatial
# Utilisation : make (ou mingw32-make sous Windows)

CC       = gcc
CFLAGS  ?= -O2 -std=c11 -Wall -Wextra -Wno-unused-parameter
CPPFLAGS = -Iinclude
LDLIBS   = -lm

CORE = src/common.c src/world.c src/index.c src/naive.c src/grid.c \
       src/spatial_hash.c src/quadtree.c src/kdtree.c src/sap.c

ifeq ($(OS),Windows_NT)
EXE = .exe
else
EXE =
endif

all: tests_run$(EXE) bench$(EXE) visu$(EXE) plot$(EXE)

tests_run$(EXE): $(CORE) tests/tests.c include/*.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $(CORE) tests/tests.c $(LDLIBS)

bench$(EXE): $(CORE) tools/bench.c include/*.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $(CORE) tools/bench.c $(LDLIBS)

visu$(EXE): $(CORE) tools/visu.c include/*.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $(CORE) tools/visu.c $(LDLIBS)

plot$(EXE): tools/plot.c
	$(CC) $(CFLAGS) -o $@ tools/plot.c $(LDLIBS)

test: tests_run$(EXE)
	./tests_run$(EXE)

clean:
	rm -f tests_run$(EXE) bench$(EXE) visu$(EXE) plot$(EXE)

.PHONY: all test clean
