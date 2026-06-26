# Makefile for mini-apc-architecture-rto-mpc-pid
# Three-Layer APC Architecture: RTO → MPC → PID
#
# Target: libapc.a (static library)
#         test_apc_architecture (test runner)
#         examples (3 executables)

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -Wpedantic -O2 -g -Wno-unused-parameter
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

INCDIR   = include
SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS     = $(SRCDIR)/apc_pid_regulatory.c \
           $(SRCDIR)/apc_mpc_dynamic.c \
           $(SRCDIR)/apc_rto_optimization.c \
           $(SRCDIR)/apc_layer_integration.c \
           $(SRCDIR)/apc_steady_state.c \
           $(SRCDIR)/apc_hierarchy_analysis.c

OBJS     = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB      = $(BUILDDIR)/libapc.a
TEST_SRC = $(TESTDIR)/test_apc_architecture.c
TEST_BIN = $(BUILDDIR)/test_apc_architecture

.PHONY: all clean test examples

all: $(LIB) examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

test: $(TEST_BIN)
	./$(TEST_BIN)

$(TEST_BIN): $(TEST_SRC) $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lapc $(LDFLAGS) -o $@

examples: $(EXAMPLEDIR)/example_pid_regulatory \
          $(EXAMPLEDIR)/example_mpc_optimization \
          $(EXAMPLEDIR)/example_three_layer_apc

$(EXAMPLEDIR)/example_pid_regulatory: $(EXAMPLEDIR)/example_pid_regulatory.c $(LIB)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lapc $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_mpc_optimization: $(EXAMPLEDIR)/example_mpc_optimization.c $(LIB)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lapc $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_three_layer_apc: $(EXAMPLEDIR)/example_three_layer_apc.c $(LIB)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lapc $(LDFLAGS) -o $@

count:
	@echo "include/ lines:"
	@cat $(INCDIR)/*.h | wc -l
	@echo "src/ .c lines:"
	@cat $(SRCDIR)/*.c | wc -l
	@echo "src/ .lean lines:"
	@cat $(SRCDIR)/*.lean | wc -l
	@echo "Total (include/ + src/):"
	@cat $(INCDIR)/*.h $(SRCDIR)/*.c $(SRCDIR)/*.lean | wc -l

audit:
	@echo "=== Filler Detection ==="
	@grep -rn "_fn[0-9]" $(SRCDIR) $(INCDIR) || echo "  OK: no _fnN"
	@grep -rn "_aux[0-9]" $(SRCDIR) $(INCDIR) || echo "  OK: no _auxN"
	@grep -rn "TODO\|FIXME\|stub\|placeholder" $(SRCDIR) $(INCDIR) $(TESTDIR) || echo "  OK: no stubs"

clean:
	rm -rf $(BUILDDIR)
	rm -f $(EXAMPLEDIR)/example_pid_regulatory
	rm -f $(EXAMPLEDIR)/example_mpc_optimization
	rm -f $(EXAMPLEDIR)/example_three_layer_apc

help:
	@echo "Targets: all, test, examples, count, audit, clean"
