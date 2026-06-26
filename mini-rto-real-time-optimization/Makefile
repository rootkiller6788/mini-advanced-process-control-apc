# ============================================================================
# Makefile for mini-rto-real-time-optimization
# Real-Time Optimization -- Steady-State Detection, Data Reconciliation,
# LP/QP/NLP Solvers, Modifier Adaptation
# ============================================================================

CC       := gcc
CFLAGS   := -std=c99 -Wall -Wextra -pedantic -O2 -g
CPPFLAGS := -I./include -D_DEFAULT_SOURCE
LDFLAGS  := -lm
AR       := ar
ARFLAGS  := rcs

SRC_DIR  := src
INC_DIR  := include
TST_DIR  := tests
EXA_DIR  := examples

RTO_SRCS := $(SRC_DIR)/rto_core.c \
            $(SRC_DIR)/rto_objective.c \
            $(SRC_DIR)/rto_constraint.c \
            $(SRC_DIR)/rto_solver.c \
            $(SRC_DIR)/rto_steady_state.c \
            $(SRC_DIR)/rto_reconciliation.c \
            $(SRC_DIR)/rto_adaptation.c

RTO_OBJS := $(RTO_SRCS:.c=.o)
LIBRTO   := librto.a

TEST_SRCS := $(wildcard $(TST_DIR)/*.c)
TEST_BINS := $(TEST_SRCS:.c=.exe)

EXAMPLE_SRCS := $(wildcard $(EXA_DIR)/*.c)
EXAMPLE_BINS := $(EXAMPLE_SRCS:.c=.exe)

.PHONY: all
all: $(LIBRTO) test examples

$(LIBRTO): $(RTO_OBJS)
	$(AR) $(ARFLAGS) $@ $^

$(SRC_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/rto_core.h
	$(CC) $(CFLAGS) $(CPPFLAGS) -c $< -o $@

.PHONY: test
test: $(TEST_BINS)
	@echo "=== Running RTO Tests ==="
	@for t in $(TEST_BINS); do \
		echo "---- $$t ----"; \
		./$$t || exit 1; \
	done
	@echo "=== All Tests Passed ==="

$(TST_DIR)/%.exe: $(TST_DIR)/%.c $(LIBRTO)
	$(CC) $(CFLAGS) $(CPPFLAGS) $< -L. -lrto $(LDFLAGS) -o $@

.PHONY: examples
examples: $(EXAMPLE_BINS)

$(EXA_DIR)/%.exe: $(EXA_DIR)/%.c $(LIBRTO)
	$(CC) $(CFLAGS) $(CPPFLAGS) $< -L. -lrto $(LDFLAGS) -o $@

.PHONY: clean
clean:
	rm -f $(SRC_DIR)/*.o
	rm -f $(LIBRTO)
	rm -f $(TST_DIR)/*.exe
	rm -f $(EXA_DIR)/*.exe

.PHONY: info
info:
	@echo "RTO Library Components:"
	@echo "  Header: $(wildcard $(INC_DIR)/*.h)"
	@echo "  Source: $(RTO_SRCS)"
	@wc -l $(INC_DIR)/*.h $(SRC_DIR)/*.c $(SRC_DIR)/*.lean
