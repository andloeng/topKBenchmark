SHELL=/bin/bash
CC=gcc
CFLAGS += -O3 -march=native -std=gnu11 -Wall -Wextra -Werror
LDFLAGS=
LDLIBS+=-lm
srcdir ?= .
MAKEFLAGS += --warn-undefined-variables
all: benchmark dirs
benchmark: benchmark.c
	$(CC) -I. -I$(srcdir) $(CFLAGS) $^ $(LDFLAGS) $(LDLIBS) -o $@
parallel: benchmark.c
	$(CC) -I. -I$(srcdir) $(CFLAGS) -fopenmp $^ $(LDFLAGS) $(LDLIBS) -o $@
asan: benchmark.c
	$(CC) -I -I$(srcdir) $(CFLAGS) -fsanitize=address -g $^ $(LDFLAGS) $(LDLIBS) -o asan
dirs:
	mkdir -p topKData
clean:
	rm benchmark
	rm -r topKData/