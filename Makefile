SHELL=/bin/bash
CC=gcc
CFLAGS += -O3 -march=native -std=gnu11 -Wall -Wextra -Werror
SRCS=benchmark.c
LDFLAGS+=
LDLIBS+=-lm
srcdir ?= .
MAKEFLAGS += --warn-undefined-variables
all: benchmark parallel asan dirs
benchmark: $(SRCS) | dirs
	$(CC) -I. -I$(srcdir) $(CFLAGS) $^ $(LDFLAGS) $(LDLIBS) -o $@
parallel: $(SRCS) | dirs
	$(CC) -I. -I$(srcdir) $(CFLAGS) -fopenmp $^ $(LDFLAGS) $(LDLIBS) -o $@
asan: $(SRCS) | dirs
	$(CC) -I -I$(srcdir) $(CFLAGS) -fsanitize=address -g $^ $(LDFLAGS) $(LDLIBS) -o asan
dirs:
	mkdir -p topKData
	mkdir -p compressTest
clean:
	rm benchmark
	rm asan
	rm parallel
	rm -r topKData/
	rm -r compressTest/