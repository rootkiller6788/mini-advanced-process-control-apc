# GPC (Generalized Predictive Control) - Makefile
# Usage: make all    - build static library and tests
#        make test   - build and run tests
#        make clean  - remove all build artifacts

CC       ?= gcc
CFLAGS   ?= -Wall -Wextra -std=c99 -O2 -g
AR       ?= ar
ARFLAGS  ?= rcs

INC_DIR  = include
SRC_DIR  = src
TST_DIR  = tests
EXM_DIR  = examples
BLD_DIR  = build

INCLUDES = -I$(INC_DIR)
LDLIBS   = -lm

SRCS     = $(SRC_DIR)/gpc_core.c \
           $(SRC_DIR)/gpc_model.c \
           $(SRC_DIR)/gpc_diophantine.c \
           $(SRC_DIR)/gpc_constraints.c \
           $(SRC_DIR)/gpc_adaptive.c

OBJS     = $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(SRCS))
LIB      = $(BLD_DIR)/libgpc.a

TEST_SRC = $(TST_DIR)/test_gpc.c
TEST_BIN = $(BLD_DIR)/test_gpc

EXAMPLE_SRCS = $(wildcard $(EXM_DIR)/*.c)
EXAMPLE_BINS = $(patsubst $(EXM_DIR)/%.c,$(BLD_DIR)/%,$(EXAMPLE_SRCS))

.PHONY: all clean test examples

all: $(LIB) $(TEST_BIN) examples

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(LIB): $(OBJS) | $(BLD_DIR)
	$(AR) $(ARFLAGS) $@ $^

$(TEST_BIN): $(TEST_SRC) $(LIB) | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lgpc $(LDLIBS) -o $@

$(BLD_DIR)/%: $(EXM_DIR)/%.c $(LIB) | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lgpc $(LDLIBS) -o $@

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EXAMPLE_BINS)

clean:
	rm -rf $(BLD_DIR)
