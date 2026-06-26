# Makefile for mini-apc-deployment-commissioning
CC       := gcc
CFLAGS   := -std=c11 -Wall -Wextra -pedantic -O2 -g
INCLUDES := -Iinclude
LDFLAGS  := -lm

BUILD_DIR := build
SRC_DIR   := src
INC_DIR   := include
TEST_DIR  := tests
EXAM_DIR  := examples

SRCS := $(SRC_DIR)/apc_project_lifecycle.c \
        $(SRC_DIR)/apc_step_test_design.c \
        $(SRC_DIR)/apc_model_validation.c \
        $(SRC_DIR)/apc_commissioning.c \
        $(SRC_DIR)/apc_monitoring.c \
        $(SRC_DIR)/apc_sustainment.c

OBJS := $(SRCS:$(SRC_DIR)/%.c=$(BUILD_DIR)/%.o)
LIB := $(BUILD_DIR)/libapc_commissioning.a
TEST_SRC := $(TEST_DIR)/test_apc_deployment.c
TEST_EXE := $(BUILD_DIR)/test_apc_deployment.exe

.PHONY: all clean test examples lines

all: $(LIB) $(TEST_EXE) examples

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(LIB): $(BUILD_DIR) $(OBJS)
	ar rcs $@ $(OBJS)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TEST_EXE): $(TEST_SRC) $(LIB) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BUILD_DIR) -lapc_commissioning $(LDFLAGS) -o $@

test: $(TEST_EXE)
	$(TEST_EXE)

lines:
	@echo "include/ lines:"
	@wc -l include/*.h
	@echo "src/ C lines:"
	@wc -l src/*.c
	@echo "Total include+src:"
	@cat include/*.h src/*.c | wc -l

clean:
	rm -rf $(BUILD_DIR)

format:
	clang-format -i include/*.h src/*.c tests/*.c examples/*.c
