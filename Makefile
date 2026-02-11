SHELL=/bin/bash
CC=gcc
CFLAGS += -O2 -std=gnu11 -Wall -Wextra -Werror
LDFLAGS=
LDLIBS+=-lm
srcdir ?= .
MAKEFLAGS += --warn-undefined-variables
all: benchmark
benchmark: benchmark.c
	$(CC) -I. -I$(srcdir) $(CFLAGS) $^ $(LDFLAGS) $(LDLIBS) -o $@
asan: benchmark.c
	$(CC) -I -I$(srcdir) $(CFLAGS) -fsanitize=address -g $^ $(LDFLAGS) $(LDLIBS) -o asan
clean:
	rm benchmark