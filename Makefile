SHELL=/bin/bash
CC:=gcc
CFLAGS += -O3 -march=native -std=gnu11 -Wall -Wextra -Werror -Iinclude
SRC_DIR := src
SRCS:=$(wildcard $(SRC_DIR)/*.c)

TARGETS := benchmark parallel asan
BUILD_DIR := build

LDFLAGS+=
LDLIBS+=-lm
srcdir ?=  .
MAKEFLAGS += --warn-undefined-variables
all: $(TARGETS) dirs
benchmark: CFLAGS_TARGET := $(CFLAGS)
benchmark: LDFLAGS_TARGET := $(LDFLAGS)
benchmark: $(BUILD_DIR)/benchmark/ $(addprefix $(BUILD_DIR)/benchmark/, $(SRCS:src/%.c=%.o)) | bin dirs
	$(CC) -I. -I$(srcdir) $(addprefix $(BUILD_DIR)/benchmark/, $(SRCS:src/%.c=%.o)) -o bin/benchmark $(LDFLAGS_TARGET) $(LDLIBS)
# 	$(CC) -I. -I$(srcdir) $(CFLAGS) $^ $(LDFLAGS) $(LDLIBS) -o bin/$@
parallel: CFLAGS_TARGET := $(CFLAGS) -fopenmp
parallel: LDFLAGS_TARGET := $(LDFLAGS) -fopenmp
parallel: $(BUILD_DIR)/parallel/ $(addprefix $(BUILD_DIR)/parallel/, $(SRCS:src/%.c=%.o)) | bin dirs
	$(CC) -I. -I$(srcdir) $(addprefix $(BUILD_DIR)/parallel/, $(SRCS:src/%.c=%.o)) -o bin/parallel $(LDFLAGS_TARGET) $(LDLIBS)

asan: CFLAGS_TARGET := $(CFLAGS) -fsanitize=address -g
asan: LDFLAGS_TARGET := -fsanitize=address
asan: $(BUILD_DIR)/asan/ $(addprefix $(BUILD_DIR)/asan/, $(SRCS:src/%.c=%.o)) | bin dirs
	$(CC) -I. -I$(srcdir) $(addprefix $(BUILD_DIR)/asan/, $(SRCS:src/%.c=%.o)) -o bin/asan $(LDFLAGS_TARGET) $(LDLIBS)
# parallel: $(SRCS) | dirs
# 	$(CC) -I. -I$(srcdir) $(CFLAGS) -fopenmp $^ $(LDFLAGS) $(LDLIBS) -o bin/$@
# asan: $(SRCS) | dirs
# 	$(CC) -I -I$(srcdir) $(CFLAGS) -fsanitize=address -g $^ $(LDFLAGS) $(LDLIBS) -o bin/asan

#Compile objects
#-MMD and -MP together will have make recompile dependents if the headers change (like if trajtypes or trajmath changes)
$(BUILD_DIR)/benchmark/%.o: src/%.c | $(BUILD_DIR)/benchmark/
	$(CC) $(CFLAGS_TARGET) -MMD -MP -c $< -o $@
$(BUILD_DIR)/parallel/%.o: src/%.c | $(BUILD_DIR)/parallel/
	$(CC) $(CFLAGS_TARGET) -MMD -MP -c $< -o $@
$(BUILD_DIR)/asan/%.o: src/%.c | $(BUILD_DIR)/asan/
	$(CC) $(CFLAGS_TARGET) -MMD -MP -c $< -o $@

#Directory creation
bin:
	mkdir -p bin
$(BUILD_DIR)/benchmark/:
	mkdir -p $@
$(BUILD_DIR)/parallel/:
	mkdir -p $@
$(BUILD_DIR)/asan/:
	mkdir -p $@

dirs:
	mkdir -p topKData
	mkdir -p compressTest
clean:
	rm -r topKData/
	rm -r compressTest/
	rm -f bin/benchmark bin/parallel bin/asan
	rmdir bin/
	rm -rf build

-include $(OBJS)