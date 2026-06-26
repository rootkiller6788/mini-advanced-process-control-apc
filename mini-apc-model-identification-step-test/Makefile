# Makefile for mini-apc-model-identification-step-test
# Builds C library, tests, examples

CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS = -lm
AR = ar
ARFLAGS = rcs

SRCDIR = src
INCDIR = include
TSTDIR = tests
EXADIR = examples
DMODIR = demos
BNCDIR = benches
BUILDDIR = build

# Source files
SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))
LIB = $(BUILDDIR)/libmid.a

# Test files
TSTS = $(wildcard $(TSTDIR)/*.c)
TSTBINS = $(patsubst $(TSTDIR)/%.c,$(BUILDDIR)/test_%,$(TSTS))

# Example files
EXAS = $(wildcard $(EXADIR)/*.c)
EXABINS = $(patsubst $(EXADIR)/%.c,$(BUILDDIR)/ex_%,$(EXAS))

.PHONY: all clean test examples lib

all: lib test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

lib: $(BUILDDIR) $(LIB)

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Test binaries
$(BUILDDIR)/test_%: $(TSTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lmid $(LDFLAGS) -o $@

# Example binaries
$(BUILDDIR)/ex_%: $(EXADIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lmid $(LDFLAGS) -o $@

test: $(TSTBINS)
	@for t in $(TSTBINS); do echo "Running $$t..."; ./$$t && echo "PASS" || echo "FAIL"; done

examples: $(EXABINS)

run-examples: examples
	@for e in $(EXABINS); do echo "Running $$e..."; ./$$e; done

clean:
	rm -rf $(BUILDDIR)

# Line count target
count:
	@echo "include/ + src/ lines: $$(cat $(INCDIR)/*.h $(SRCDIR)/*.c | wc -l)"

# Lean check
lean:
	@echo "Lean 4 formalization: src/model_identification.lean"
	@wc -l src/model_identification.lean
